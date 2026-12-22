#include "base_call.h"
#include "reverse_complement.h"
#include <iostream>
#include <string>
#include <sys/stat.h>
#include <fstream>
#include <unistd.h>
#include <cmath>
#include <algorithm>
#include <cstdlib>
#include <sys/mman.h>
#include <chrono>
#include "thread_pool.h"
#include "induce_seq.h"
#include <limits>
#include <filesystem>
#include <unordered_set>
#include <unordered_map>

#include "support_functions.h"
#include "fileio.h"
#include "parameter_handler.h"
#include "sddfile_handler.h"
#include "random_generator.h"
#include "fastafile_handler.h"
#include "mutationfile_handler.h"
#include "sequencing.h"
#include "quality_sampler.h"
#include "summary_report.h"
#include "run_integrity.h"
#include <sys/resource.h>

namespace {
// An explicit data directory always wins, even when invalid. Silently falling
// back to a different set of defaults would make a run hard to reproduce.
std::string data_directory(const std::filesystem::path& program) {
    namespace fs = std::filesystem;
    if (const char* configured = std::getenv("RADISEQ_DATA_DIR"))
        return configured;

    // Resolve symlinks and PATH invocations on Linux. On other systems an
    // explicit path such as ../RadiSeq also identifies the installation.
    std::error_code error;
    auto executable = fs::canonical("/proc/self/exe", error);
    if (error && program.has_parent_path())
        executable = fs::canonical(program, error);
    if (!error) {
        const auto data = executable.parent_path() / "radiSeqData";
        if (fs::is_regular_file(data / "NGSDefaultParameters.txt"))
            return data.string();
    }
    throw std::runtime_error(
        "Cannot locate radiSeqData next to RadiSeq. "
        "Set RADISEQ_DATA_DIR to the directory containing NGSDefaultParameters.txt.");
}

// Record the resolved settings and hash the actual inputs for both protocols.
// The output list and achieved counts are added only after the writers finish.
radiseq::Json build_manifest(NGSParameters& parameters, NGSsdd& sdd, const std::string& data_dir,
                             const std::string& user_parameter_file, const std::string& program,
                             std::size_t workers) {
    radiseq::Json manifest = {{"resolved_mode", parameters.resolved_mode_summary()},
                              {"sequencer", *parameters.get_sequencer()},
                              {"requested_seed", parameters.get_requested_seed()},
                              {"effective_seed", parameters.get_random_seed()},
                              {"requested_coverage", parameters.get_total_read_coverage()},
                              {"read_length", parameters.get_read_length()},
                              {"paired_end", parameters.get_paired_end_sequencing()},
                              {"compression", parameters.get_induce_config().compress_output},
                              {"thread_budget", parameters.get_phase_thread_budget()},
                              {"worker_count", workers},
                              {"cells_in_sample", parameters.get_num_of_cells_in_sample()},
                              {"cells_requested", parameters.get_num_of_cells_to_sequence()}};
    auto inputs = radiseq::Json::array();
    auto input = [&](const std::string& role, const std::string& path) {
        if (!path.empty())
            inputs.push_back({{"role", role}, {"path", path}, {"sha256", radiseq::sha256_file(path)}});
    };
    input("parameters", user_parameter_file);
    input("default_parameters", data_dir + "/NGSDefaultParameters.txt");
    for (const auto& path : parameters.get_sddfile_path())
        input("SDD", path);
    if (parameters.get_adjust_damages_with_actual_dose())
        for (const auto& path : *parameters.get_actual_dosefile_path())
            input("actual_dose", path);
    if (!parameters.get_input_mutations_path()->empty())
        input("mutation_replay", *parameters.get_input_mutations_path());
    if (!parameters.get_induce_config().enabled || parameters.get_induce_config().generate_reads) {
        manifest["quality_sampler"] =
            radiseq::quality::method_name(radiseq::quality::selected_method());
        input("read1_quality", *parameters.get_r1_quality_profile());
        if (parameters.get_paired_end_sequencing())
            input("read2_quality", *parameters.get_r2_quality_profile());
    }
    if (parameters.get_induce_config().enabled) {
        const auto& c = parameters.get_induce_config();
        input("induce_defaults", data_dir + "/InduceSeqDefaultParameters.txt");
        input("induce_parameters", c.parameter_path);
        input("induce_fragments", c.fragment_path);
        input("induce_capture", c.probability_path);
    } else if (parameters.get_is_fragment_distribution_from_file())
        input("fragment_distribution", *parameters.get_fragment_size_distribution_path());
    manifest["inputs"] = std::move(inputs);
    manifest["parameter_assignments"] = parameters.get_assigned_parameters();
    manifest["model_chromosome_lengths"] = *sdd.get_chrom_size_bp();
    manifest["reference_length_policy"] = parameters.exact_reference_lengths() ? "exact" : "tolerance";
    manifest["reference_length_tolerance_percent"] =
        parameters.get_max_acceptable_seq_length_difference();
    if (!parameters.get_induce_config().enabled)
        manifest["fastq_mode"] = radiseq::fastq_mode(parameters);
    manifest["base_call_method"] = radiseq::basecall::active().name;
    manifest["reverse_complement"] = radiseq::rc::active().name;
    manifest["build_version"] = "3.0-release-safety-candidate";
    const std::string executable =
        std::filesystem::is_regular_file("/proc/self/exe") ? "/proc/self/exe" : program;
    if (std::filesystem::is_regular_file(executable))
        manifest["executable_sha256"] = radiseq::sha256_file(executable);
    return manifest;
}

// Distinct biological IDs can share the same reference template. Retain draw
// order for output names, sorting only the subset used for SDD construction.
std::vector<int> select_cells(int population, int requested) {
    std::vector<int> selected_cells;
    selected_cells.reserve(requested);
    std::unordered_set<int> selected_ids;
    selected_ids.reserve(requested);
    while (selected_cells.size() < static_cast<std::size_t>(requested)) {
        const int id = rng::rand_int(1, population);
        if (selected_ids.insert(id).second)
            selected_cells.push_back(id);
    }
    return selected_cells;
}

using CellWeights = std::vector<std::vector<double>>;
using ExposureWeights = std::unordered_map<std::size_t, std::vector<double>>;

// Mutation generation is serial and has a dedicated random stream. Keep the
// report delimiters stable across runs, including controls with no events.
CellWeights prepare_mutated_cells(NGSParameters& parameters, const std::string& scratch,
                                  const radiseq::GenomeRecords& reference, long ref_seq_length,
                                  radiseq::GenomeRegistry& genomes) {
    if (parameters.get_number_of_cells_to_mutate() > parameters.get_num_of_cells_in_sample())
        throw std::runtime_error("number_of_cells_to_mutate exceeds number_of_cells_in_sample");
    CellWeights mutated_weights(static_cast<std::size_t>(parameters.get_number_of_cells_to_mutate()));
    const std::string mutation_report = *parameters.get_output_directory() + "/mutations.txt";
    clearFile(mutation_report);
    report_mutations(mutation_report, "Mutation file open.\n");
    if (parameters.get_simulation_mode().mutagen) {
        const bool edit_maps = parameters.get_pipeline_config().mutation_edit_maps;
        std::cout << "\n ----- Adding mutations to cells according to parameters -----" << std::endl;
        for (int i = 0; i < parameters.get_number_of_cells_to_mutate(); i++) {
            radiseq::check_interrupted();

            std::string mutated_fasta = "/Mutated_cell_" + std::to_string(i + 1) + ".fa";
            auto* records = edit_maps ? &genomes[mutated_fasta.substr(1)] : nullptr;
            mutated_weights[i] =
                buildMutatedCellGenome_from_MM(scratch, mutated_fasta, mutation_report, reference,
                                               ref_seq_length, parameters, records);
            if (records) {
                std::size_t pieces = 0, bases = 0;
                for (const auto& record : *records) {
                    pieces += record.sequence.piece_count();
                    bases += record.sequence.size();
                }
                std::cout << "Mutation edit map: " << mutated_fasta.substr(1)
                          << " records=" << records->size() << " pieces=" << pieces
                          << " logical_bases=" << bases << '\n';
            }
        }
    }
    report_mutations(mutation_report, "Mutation file closed.\n");
    return mutated_weights;
}

// Only selected exposures need a second representation. Workers read the
// same immutable reference. The coordinator alone updates the registry.
ExposureWeights prepare_damaged_cells(NGSParameters& parameters, NGSsdd& sdd, radiseq::ThreadPool& pool,
                                      const std::vector<std::size_t>& damaged_ids,
                                      const std::string& scratch,
                                      const radiseq::GenomeRecords& reference,
                                      const std::vector<long>& actual_lengths,
                                      radiseq::GenomeRegistry& genomes) {
    ExposureWeights damaged_weights;
    const auto& sdd_paths = parameters.get_sddfile_path();
    // Flat cell tasks: one run-wide pool, no nested teams or worker waits.
    const auto damaged = damaged_ids.size();
    if (damaged) {
        std::cout << "\n ----- Building damaged genomes of the irradiated cells ----- \n";
        const auto lanes = std::max<std::size_t>(
            1, std::min<std::size_t>(pool.size(), parameters.get_phase_thread_budget()));
        const bool sdd_maps = parameters.get_pipeline_config().sdd_edit_maps;
        const bool adjust = parameters.get_adjust_damages_with_actual_dose();
        const std::uint32_t seed = parameters.get_random_seed() ? parameters.get_random_seed()
                                                                : (adjust ? std::random_device{}() : 0);
        for (std::size_t first = 0; first < damaged;) {
            const auto count = std::min(lanes, damaged - first);
            // Wait on every submitted task even if submission, parsing or
            // publication throws; reference and input data must remain alive.
            radiseq::TaskBatch<radiseq::SddGenome> batch;
            batch.jobs.reserve(count);
            for (std::size_t j = 0; j < count; ++j)
                batch.jobs.emplace_back(pool.submit([&, cell = damaged_ids[first + j]] {
                    radiseq::check_interrupted();
                    auto damage = sdd.read_exposure(sdd_paths, cell, adjust, seed);
                    for (const auto& group : damage)
                        for (const auto& site : group)
                            radiseq::validate_damage_bounds(actual_lengths, site.first, site.second);
                    auto result = radiseq::build_sdd_edit_map(reference, damage);
                    if (!sdd_maps)
                        radiseq::write_genome_fasta(scratch + "/Damaged_cell_" +
                                                        std::to_string(cell + 1) + ".fa",
                                                    result.records);
                    return result;
                }));
            // Publish in cell-index order; each task only reads shared reference.
            for (std::size_t j = 0; j < count; ++j) {
                auto result = batch.jobs[j].get();
                const auto cell = damaged_ids[first + j];
                const auto name = "Damaged_cell_" + std::to_string(cell + 1) + ".fa";
                std::size_t bases = 0, pieces = 0;
                for (const auto& record : result.records) {
                    bases += record.sequence.size();
                    pieces += record.sequence.piece_count();
                }
                std::cout << "SDD edit map: " << name << " records=" << result.records.size()
                          << " pieces=" << pieces << " logical_bases=" << bases
                          << " ignored_sites=" << result.ignored_sites << '\n';
                if (result.ignored_sites)
                    std::cerr << "WARNING: " << result.ignored_sites
                              << " SDD sites outside corresponding reference chromosome ignored\n";
                damaged_weights[cell] = std::move(result.weights);
                if (sdd_maps)
                    genomes.emplace(name, std::move(result.records));
                std::cout << "\n Built damage genomes of " << first + j + 1 << " cells \n";
            }
            first += count;
        }
        std::cout << "\n Building of all the damaged cell genomes is now complete \n";
    } else if (!sdd_paths.empty())
        std::cout
            << "\n No sampled SDD-damaged cells; using undamaged reference for non-mutated cells.\n";
    return damaged_weights;
}
} // namespace

int main(int argc, char* argv[]) try {
    radiseq::install_interrupt_handlers();
    const auto start_time = std::chrono::high_resolution_clock::now();
    ascii_art();
    checkArgument(argc, argv);
    const std::string user_parameter_file{argv[1]};
    auto data_dir = data_directory(argv[0]);

    NGSParameters parameters;
    std::cout << "\n ----- Initiating parameter file processing ----- " << std::endl;
    parameters.process_parameterFile(&user_parameter_file, parameters, &data_dir);
    std::cout << "\n Successfully completed the parameter file processing \n";
    const int thread_budget = parameters.get_phase_thread_budget();
    radiseq::ThreadPool pool(
        parameters.get_induce_config().enabled
            ? static_cast<std::size_t>(std::max(0, thread_budget - 1))
            : radiseq::pool_workers(parameters.get_number_of_threads(),
                                    parameters.get_pipeline_config().total_thread_budget));
    std::cout << "Unified native worker pool: workers=" << pool.size() << " coordinator=1\n";
    GCBias::set_GCbias_slope(parameters.get_degree_of_GC_bias());
    GCBias::set_GCbias_binSize(parameters.get_GC_binSize());

    NGSsdd sdd;
    radiseq::ReferenceScan scan;
    const bool from_sdd = !parameters.get_sddfile_path().empty();
    if (from_sdd) {
        std::cout << "\n ----- Initiating SDD file processing ----- " << std::endl;
        sdd.process_sddfile(sdd, parameters);
    } else {
        scan = radiseq::scan_reference(*parameters.get_reference_genome(), true);
        sdd.initialize_reference_layout(parameters, scan.records);
    }
    parameters.finalize_simulation_mode(sdd.get_num_of_exposures(), sdd.get_num_chrom(),
                                        sdd.get_chrom_mapping(), from_sdd);
    std::cout << "\nResolved simulation configuration\n"
              << parameters.resolved_mode_summary() << std::endl;

    if (from_sdd)
        std::cout << "\n Found " << sdd.get_num_of_exposures() << " damaged cells in the SDD file(s)\n";
    const bool replay = !parameters.get_input_mutations_path()->empty();
    if (replay && !check_mutation_file(*parameters.get_input_mutations_path()))
        throw std::runtime_error("Invalid input_mutations_path: " +
                                 *parameters.get_input_mutations_path());
    if (replay && parameters.get_number_of_cells_to_mutate() != 1)
        throw std::runtime_error(
            "Mutation JSON replay requires number_of_cells_to_mutate = 1 (one saved cell per JSON)");
    const auto prefix = *parameters.get_output_fastq_filename_prefix();
    if (prefix.empty() || prefix == "." || prefix == ".." || prefix.find('/') != std::string::npos ||
        prefix.find('\\') != std::string::npos)
        throw std::runtime_error("output_FASTQ_filename_prefix must be a filename prefix, not a path");
    const auto output_directory = *parameters.get_output_directory();
    radiseq::RunTransaction transaction(output_directory);
    parameters.set_staged_output(transaction.stage().string(), transaction.root().string());
    const auto scratch = (transaction.stage() / "temp").string();
    auto manifest =
        build_manifest(parameters, sdd, data_dir, user_parameter_file, argv[0], pool.size());
    auto commit_run = [&] {
        if (!parameters.get_reference_identity().empty())
            manifest["reference_identity"] = radiseq::Json::parse(parameters.get_reference_identity());
        else
            manifest["reference_identity"] = nullptr;
        manifest["selected_cell_ids"] = report_selected_cell_ids;
        manifest["reads_per_cell"] = report_selected_cell_reads;
        if (report_selected_cell_ids.size() != report_selected_cell_reads.size())
            throw std::runtime_error("Manifest selected-cell/read count mismatch");
        manifest["wall_seconds"] =
            std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - start_time)
                .count();
        struct rusage usage{};
        if (getrusage(RUSAGE_SELF, &usage) == 0)
            manifest["peak_rss_native"] = usage.ru_maxrss;
#ifdef __APPLE__
        manifest["peak_rss_unit"] = "bytes";
#else
        manifest["peak_rss_unit"] = "KiB (Linux)";
#endif
        transaction.commit(std::move(manifest));
        std::cout << "Completed outputs committed to " << transaction.root() << '\n';
    };
    if (parameters.get_induce_config().enabled) {
        radiseq::run_induce_seq(parameters, sdd, pool, scratch, user_parameter_file);
        commit_run();
        return EXIT_SUCCESS;
    }
    if (from_sdd)
        scan = radiseq::scan_reference(*parameters.get_reference_genome());
    const auto identity = radiseq::reference_identity(
        scan, sdd.get_num_chrom(), sdd.get_chrom_mapping(),
        from_sdd ? 2 : parameters.get_simulation_mode().unpaired_chromosomes,
        from_sdd && !parameters.exact_reference_lengths());
    const auto actual_lengths = radiseq::reference_lengths(identity);
    radiseq::validate_reference_lengths(*sdd.get_chrom_size_bp(), actual_lengths,
                                        parameters.get_max_acceptable_seq_length_difference(),
                                        !from_sdd || parameters.exact_reference_lengths());
    parameters.set_reference_identity(identity.dump());

    const bool mutations_enabled = parameters.get_simulation_mode().mutagen;

    std::cout << "\n Constructing an un-damaged cell model" << std::endl;
    // The template must outlive every edit map and worker that borrows its bases.
    const std::string template_path = scratch + "/Undamaged_cell.fa";
    const auto template_size = radiseq::reference_template_bytes(actual_lengths);
    StorageEstimate template_storage;
    template_storage.required_scratch = static_cast<long long>(template_size);
    checkStorageSize(output_directory, template_storage, "reference template");
    char* template_data = createMemoryMappedFile(template_path, template_size);

    struct TemplateOwner {
        char* data;
        std::size_t size;

        ~TemplateOwner() { munmap(data, size); }
    } template_owner{template_data, template_size};

    // Build the UndamagedGenomeTemplate file and the memory map
    std::vector<double> ref_chrm_weights;
    double average_GC_content;
    long ref_seq_length = buildUndamagedGenomeTemplate_MM(
        template_data, template_size, sdd.get_num_chrom(), sdd.get_chrom_mapping(),
        parameters.get_reference_genome(), ref_chrm_weights, &average_GC_content,
        parameters.get_GC_binSize(),
        from_sdd ? 2 : parameters.get_simulation_mode().unpaired_chromosomes);
    if (ref_seq_length <= 0)
        throw std::runtime_error("Empty reference genome");
    if (mprotect(template_data, template_size, PROT_READ) != 0)
        throw std::runtime_error("Could not protect immutable genome template");
    radiseq::GenomeRegistry genomes;
    const auto& reference =
        genomes
            .emplace("Undamaged_cell.fa",
                     radiseq::index_reference_template(template_data, template_size))
            .first->second;
    const bool edit_maps = parameters.get_pipeline_config().mutation_edit_maps;
    const bool is_bulk = *parameters.get_sequencing_mode() == "bulk";
    const auto nominal_reads =
        estimateReadCount(parameters.get_total_read_coverage(), ref_seq_length,
                          parameters.get_read_length(), parameters.get_paired_end_sequencing(), is_bulk,
                          static_cast<std::size_t>(sdd.get_num_chrom()) * 2ULL *
                              parameters.get_num_of_cells_to_sequence());
    checkStorageSize(
        output_directory,
        estimateStorage(
            template_size,
            parameters.get_pipeline_config().sdd_edit_maps ? 0 : sdd.get_num_of_damagedCells_toBuild(),
            mutations_enabled && !edit_maps ? parameters.get_number_of_cells_to_mutate() : 0,
            nominal_reads, parameters.get_read_length()),
        "remaining genomes and reads");
    if (reference.size() != 2 * actual_lengths.size())
        throw std::runtime_error("Reference template chromosome count changed");
    for (std::size_t i = 0; i < actual_lengths.size(); ++i)
        if (reference[2 * i].sequence.size() != static_cast<std::size_t>(actual_lengths[i]) ||
            reference[2 * i + 1].sequence.size() != static_cast<std::size_t>(actual_lengths[i]))
            throw std::runtime_error("Reference template length changed");
    std::cout << "\n Successfully validated the reference genome layout " << std::endl;

    const auto mutated_weights =
        prepare_mutated_cells(parameters, scratch, reference, ref_seq_length, genomes);

    const int population = parameters.get_num_of_cells_in_sample();
    const int requested = parameters.get_num_of_cells_to_sequence();
    const int damaged_population = std::min(sdd.get_num_of_exposures(), population);
    const auto selected_cells = select_cells(population, requested);
    report_selected_cell_ids = selected_cells;
    std::vector<std::size_t> damaged_ids;
    for (int id : selected_cells)
        if (id <= damaged_population)
            damaged_ids.push_back(static_cast<std::size_t>(id - 1));
    std::sort(damaged_ids.begin(), damaged_ids.end());

    const auto damaged_weights = prepare_damaged_cells(parameters, sdd, pool, damaged_ids, scratch,
                                                       reference, actual_lengths, genomes);

    // Keep output order aligned with sampled biological IDs.
    std::vector<std::string> selected_genomes;
    CellWeights selected_weights;
    for (int cell_id : selected_cells) {
        if (cell_id <= damaged_population) {
            selected_genomes.push_back("Damaged_cell_" + std::to_string(cell_id) + ".fa");
            selected_weights.push_back(damaged_weights.at(static_cast<std::size_t>(cell_id - 1)));
        } else if (mutations_enabled && cell_id <= parameters.get_number_of_cells_to_mutate()) {
            selected_genomes.push_back("Mutated_cell_" + std::to_string(cell_id) + ".fa");
            selected_weights.push_back(mutated_weights[cell_id - 1]);
        } else {
            selected_genomes.push_back("Undamaged_cell.fa");
            selected_weights.push_back(ref_chrm_weights);
        }
    }

    // The generated FASTAs now exist; do not count their space again.
    // For single-cell, use exact reference bases and generated FASTA logical
    // sizes (including headers/padding) as an upper estimate for altered cells.
    long double read_target = nominal_reads;
    if (!is_bulk) {
        long double bytes = 0;
        std::size_t records = 0;
        for (std::size_t i = 0; i < selected_genomes.size(); ++i) {
            if (selected_genomes[i] == "Undamaged_cell.fa")
                bytes += 2.0L * ref_seq_length;
            else if (const auto it = genomes.find(selected_genomes[i]); it != genomes.end()) {
                for (const auto& record : it->second)
                    bytes += record.sequence.size();
            } else
                bytes +=
                    std::filesystem::file_size(std::filesystem::path(scratch) / selected_genomes[i]);
            records += selected_weights[i].size() / 2;
        }
        read_target = estimateReadCount(parameters.get_total_read_coverage() * 0.5 /
                                            parameters.get_num_of_cells_to_sequence(),
                                        bytes, parameters.get_read_length(),
                                        parameters.get_paired_end_sequencing(), false, records);
    }
    checkStorageSize(output_directory,
                     estimateStorage(0, 0, 0, read_target, parameters.get_read_length()),
                     "FASTQ output only");

    if (*parameters.get_sequencing_mode() == "single") {
        std::cout << "\n ----- Initiating Single-cell sequencing of "
                  << parameters.get_num_of_cells_to_sequence() << " cells -----" << std::endl;
        single_cell_sequencing(parameters, selected_genomes, &genomes, &pool);
        std::cout << "\n Single-cell sequencing of cells are now complete. You can find the sequenced "
                     "FASTQ files in the output folder: "
                  << output_directory << "\n";
    } else {
        std::cout << "\n ----- Initiating Bulk-cell sequencing of "
                  << parameters.get_num_of_cells_to_sequence() << " cells -----" << std::endl;
        bulk_cell_sequencing(parameters, selected_genomes, selected_weights, ref_seq_length, &genomes,
                             &pool);
        std::cout << "\n Bulk-cell sequencing of cells are now complete. You can find the sequenced "
                     "FASTQ files in the output folder: \""
                  << output_directory << "\"\n\n";
    }

    auto end_time = std::chrono::high_resolution_clock::now();

    // Make the summary report of the run if specified
    if (parameters.get_summary_report()) {
        std::chrono::duration<double> duration = end_time - start_time;
        report_cpu_time_used = std::chrono::duration_cast<std::chrono::minutes>(duration).count();
        report_parameterFileName = user_parameter_file;
        report_ref_seq_length = ref_seq_length;
        report_GC_content = average_GC_content;
        generate_run_summaryReport(parameters, sdd);
    }

    // Publication is last; transaction owns scratch and staged outputs.
    commit_run();
    return EXIT_SUCCESS;
} catch (const std::exception& error) {
    std::cerr << "\nERROR: " << error.what() << '\n';
    return EXIT_FAILURE;
}
