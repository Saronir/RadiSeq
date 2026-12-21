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
#include <sstream>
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


int main(int argc, char* argv[]) try {
    
    radiseq::install_interrupt_handlers();
    auto start_time = std::chrono::high_resolution_clock::now();                                                // Get the starting time of the run (for run time calculation)                                                                                       // Getting the starting time of the program

    /*std::string hold;
    std::getline(std::cin, hold);*/
    
    const char* dataFolder = std::getenv("RADISEQ_DATA_DIR");                                                   // Getting the environment variable "RADISEQ_DATA" which holds the position of the radiSeqData folder path
    std::string dataFolderPath;                                                                                 // Variable to hold the string value of the environment variable
    if (dataFolder != nullptr){                                                                                 // Check if the environment variable is set. If not, exit with error message
        dataFolderPath = dataFolder;                                                                            // Convert the environment variable to a C++ string
    }else{                                                                                
        std::cerr<<"\n ERROR: The environment variable \"RADISEQ_DATA_DIR\" is not set correctly \n"
                 <<" Refer to the installation instructions in README \n";
        exit(EXIT_FAILURE);
    }

    ascii_art();                                                                                                // Prints the program name in output       
    checkArgument(argc, argv);                                                                                  // Check if parameter file is provided as an argument. If not, print error and exit. 
    const std::string user_parameter_file{argv[1]};                                                             // Defining the path to the user-specified parameter file
    
    //-------------- Stage 1: Reading the UserParameter file -----------------//
    NGSParameters parameters;                                                                                   // Initializing parameters of the class NGSParameters
    std::cout<<"\n ----- Initiating parameter file processing ----- "<<std::endl;
    parameters.process_parameterFile(&user_parameter_file, parameters, &dataFolderPath);                        // Set sequencing parameters using user-specified parameter file. Undefined parameters will default
    std::cout<<"\n Successfully completed the parameter file processing \n";
    const int nThreads_User=parameters.get_phase_thread_budget();
    radiseq::ThreadPool pool(parameters.get_induce_config().enabled
        ? static_cast<std::size_t>(std::max(0,nThreads_User-1))
        : radiseq::pool_workers(parameters.get_number_of_threads(),
                               parameters.get_pipeline_config().total_thread_budget));
    std::cout<<"Unified native worker pool: workers="<<pool.size()<<" coordinator=1\n";
    GCBias::set_GCbias_slope(parameters.get_degree_of_GC_bias());                                               // Set the GC Bias slope from parameters for later. Slope of zero for no bias.
    GCBias::set_GCbias_binSize(parameters.get_GC_binSize());                                                    // Set the GC fraction calculating bin size.

    //-------------- Stage 2: Reading all the SDD files -----------------//
    NGSsdd SDDdata;                                                                                             // Initializing SDDdata of the class NGSsdd
    radiseq::ReferenceScan scan;
    const bool from_sdd=!parameters.get_sddfile_path().empty();
    if(from_sdd) {
        std::cout<<"\n ----- Initiating SDD file processing ----- "<<std::endl;
        SDDdata.process_sddfile(SDDdata, parameters);
    } else {
        scan=radiseq::scan_reference(*parameters.get_reference_genome(),true);
        SDDdata.initialize_reference_layout(parameters,scan.records);
    }
    parameters.finalize_simulation_mode(SDDdata.get_num_of_exposures(),SDDdata.get_num_chrom(),SDDdata.get_chrom_mapping(),from_sdd);
    std::cout<<"\nResolved simulation configuration\n"<<parameters.resolved_mode_summary()<<std::endl;

    if(from_sdd) std::cout<<"\n Found "<<SDDdata.get_num_of_exposures()<<" damaged cells in the SDD file(s)\n";
    const bool replay = !parameters.get_input_mutations_path()->empty();
    if (replay && !check_mutation_file(*parameters.get_input_mutations_path()))
        throw std::runtime_error("Invalid input_mutations_path: "+*parameters.get_input_mutations_path());
    if (replay && parameters.get_number_of_cells_to_mutate()!=1)
        throw std::runtime_error("Mutation JSON replay requires number_of_cells_to_mutate = 1 (one saved cell per JSON)");
    const auto prefix=*parameters.get_output_fastq_filename_prefix();
    if(prefix.empty()||prefix=="."||prefix==".."||prefix.find('/')!=std::string::npos||prefix.find('\\')!=std::string::npos)
        throw std::runtime_error("output_FASTQ_filename_prefix must be a filename prefix, not a path");
    const auto output_directory=*parameters.get_output_directory();
    radiseq::RunTransaction transaction(output_directory);
    parameters.set_staged_output(transaction.stage().string(),transaction.root().string());
    const auto tempFolderPath=(transaction.stage()/"temp").string();
    radiseq::Json manifest={{"resolved_mode",parameters.resolved_mode_summary()},
        {"sequencer",*parameters.get_sequencer()},{"requested_seed",parameters.get_requested_seed()},{"effective_seed",parameters.get_random_seed()},
        {"requested_coverage",parameters.get_total_read_coverage()},
        {"read_length",parameters.get_read_length()},{"paired_end",parameters.get_paired_end_sequencing()},
        {"compression",parameters.get_induce_config().compress_output},
        {"thread_budget",nThreads_User},{"worker_count",pool.size()},
        {"cells_in_sample",parameters.get_num_of_cells_in_sample()},
        {"cells_requested",parameters.get_num_of_cells_to_sequence()}};
    auto inputs=radiseq::Json::array();
    auto input=[&](const std::string& role,const std::string& path){if(!path.empty())inputs.push_back({{"role",role},{"path",path},{"sha256",radiseq::sha256_file(path)}});};
    input("parameters",user_parameter_file);input("default_parameters",dataFolderPath+"/NGSDefaultParameters.txt");
    for(const auto& path:parameters.get_sddfile_path())input("SDD",path);
    if(parameters.get_adjust_damages_with_actual_dose())for(const auto& path:*parameters.get_actual_dosefile_path())input("actual_dose",path);
    if(replay)input("mutation_replay",*parameters.get_input_mutations_path());
    if(!parameters.get_induce_config().enabled||parameters.get_induce_config().generate_reads){
        manifest["quality_sampler"]=radiseq::quality::method_name(radiseq::quality::selected_method());
        input("read1_quality",*parameters.get_r1_quality_profile());
        if(parameters.get_paired_end_sequencing())input("read2_quality",*parameters.get_r2_quality_profile());
    }
    if(parameters.get_induce_config().enabled){const auto& c=parameters.get_induce_config();input("induce_defaults",dataFolderPath+"/InduceSeqDefaultParameters.txt");input("induce_parameters",c.parameter_path);input("induce_fragments",c.fragment_path);input("induce_capture",c.probability_path);}
    else if(parameters.get_is_fragment_distribution_from_file())input("fragment_distribution",*parameters.get_fragment_size_distribution_path());
    manifest["inputs"]=std::move(inputs);
    manifest["parameter_assignments"]=parameters.get_assigned_parameters();
    manifest["model_chromosome_lengths"]=*SDDdata.get_chrom_size_bp();
    manifest["reference_length_policy"]=parameters.exact_reference_lengths()?"exact":"tolerance";
    manifest["reference_length_tolerance_percent"]=parameters.get_max_acceptable_seq_length_difference();
    if(!parameters.get_induce_config().enabled)
        manifest["fastq_mode"]=radiseq::fastq_mode(parameters);
    manifest["base_call_method"]=radiseq::basecall::active().name;
    manifest["reverse_complement"]=radiseq::rc::active().name;
    manifest["build_version"]="3.0-release-safety-candidate";
    const std::string executable=std::filesystem::is_regular_file("/proc/self/exe")?"/proc/self/exe":argv[0];
    if(std::filesystem::is_regular_file(executable))manifest["executable_sha256"]=radiseq::sha256_file(executable);
    auto commit_run=[&]{
        if(!parameters.get_reference_identity().empty())manifest["reference_identity"]=radiseq::Json::parse(parameters.get_reference_identity());
        else manifest["reference_identity"]=nullptr;
        manifest["selected_cell_ids"]=report_selected_cell_ids;
        manifest["reads_per_cell"]=report_selected_cell_reads;
        if(report_selected_cell_ids.size()!=report_selected_cell_reads.size())throw std::runtime_error("Manifest selected-cell/read count mismatch");
        manifest["wall_seconds"]=std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-start_time).count();
        struct rusage usage{};if(getrusage(RUSAGE_SELF,&usage)==0)manifest["peak_rss_native"]=usage.ru_maxrss;
#ifdef __APPLE__
        manifest["peak_rss_unit"]="bytes";
#else
        manifest["peak_rss_unit"]="KiB (Linux)";
#endif
        transaction.commit(std::move(manifest));
        std::cout<<"Completed outputs committed to "<<transaction.root()<<'\n';
    };
    if(parameters.get_induce_config().enabled) {
        radiseq::run_induce_seq(parameters,SDDdata,pool,tempFolderPath,user_parameter_file);
        commit_run();return EXIT_SUCCESS;
    }
    if(from_sdd) scan=radiseq::scan_reference(*parameters.get_reference_genome());
    const auto identity=radiseq::reference_identity(scan,SDDdata.get_num_chrom(),SDDdata.get_chrom_mapping(),
        from_sdd?2:parameters.get_simulation_mode().unpaired_chromosomes,from_sdd&&!parameters.exact_reference_lengths());
    const auto actual_lengths=radiseq::reference_lengths(identity);
    radiseq::validate_reference_lengths(*SDDdata.get_chrom_size_bp(),actual_lengths,
        parameters.get_max_acceptable_seq_length_difference(),!from_sdd||parameters.exact_reference_lengths());
    parameters.set_reference_identity(identity.dump());

    const bool mutations_enabled = parameters.get_simulation_mode().mutagen;

    std::cout<<"\n Constructing an un-damaged cell model"<<std::endl;
    // Generating an undamaged cell genome template. This is used later to create damaged cell genomes. 
    long ref_genomeFile_size = fileSize_bytes(*parameters.get_reference_genome());                              // Find the size of the reference sequence file
    std::string genomeTemplatePath = tempFolderPath+"/Undamaged_cell.fa";                                       // Name of the undamaged fasta file template
    if (ref_genomeFile_size<=0 || ref_genomeFile_size>std::numeric_limits<long>::max()/4)
        throw std::runtime_error("Invalid reference FASTA size");
    size_t templateSize = static_cast<size_t>(ref_genomeFile_size)*4;
    StorageEstimate template_storage;
    template_storage.required_scratch=static_cast<long long>(templateSize);
    checkStorageSize(output_directory,template_storage,"reference template");
    char* genomeTemplate_data = createMemoryMappedFile(genomeTemplatePath,templateSize);                        // Generate a memory-map placeholder to store the memory map of the undamaged fasta file as it gets created later
    // The immutable reference outlives all cell maps and sequencing tasks.
    struct TemplateOwner {
        char* data; std::size_t size;
        ~TemplateOwner(){munmap(data,size);}
    } template_owner{genomeTemplate_data,templateSize};
    // Build the UndamagedGenomeTemplate file and the memory map
    std::vector<double> ref_chrm_weights;                                                                       // Vector to store the weights of each chromosomes scaled according to its length
    double average_GC_content;                                                                                  // Variable to hold the average GC content of the reference genome. It is (num of G+C)/(ref_seq_length)   
    long ref_seq_length = buildUndamagedGenomeTemplate_MM(genomeTemplate_data, templateSize, SDDdata.get_num_chrom(), SDDdata.get_chrom_mapping(), parameters.get_reference_genome(), ref_chrm_weights, &average_GC_content, parameters.get_GC_binSize(), from_sdd?2:parameters.get_simulation_mode().unpaired_chromosomes);
    if (ref_seq_length<=0) throw std::runtime_error("Empty reference genome");
    if(mprotect(genomeTemplate_data,templateSize,PROT_READ)!=0)
        throw std::runtime_error("Could not protect immutable genome template");
    radiseq::GenomeRegistry genomes;
    const auto& reference=genomes.emplace("Undamaged_cell.fa",
        radiseq::index_reference_template(genomeTemplate_data,templateSize)).first->second;
    const bool edit_maps=parameters.get_pipeline_config().mutation_edit_maps;
    const bool is_bulk = *parameters.get_sequencing_mode()=="bulk";
    const auto nominal_reads=estimateReadCount(parameters.get_total_read_coverage(),
        ref_seq_length,parameters.get_read_length(),parameters.get_paired_end_sequencing(),
        is_bulk,static_cast<std::size_t>(SDDdata.get_num_chrom())*2ULL*parameters.get_num_of_cells_to_sequence());
    checkStorageSize(output_directory,estimateStorage(templateSize,parameters.get_pipeline_config().sdd_edit_maps ? 0 : SDDdata.get_num_of_damagedCells_toBuild(),
        mutations_enabled && !edit_maps ? parameters.get_number_of_cells_to_mutate() : 0,nominal_reads,
        parameters.get_read_length()),"remaining genomes and reads");
    if(reference.size()!=2*actual_lengths.size())throw std::runtime_error("Reference template chromosome count changed");
    for(std::size_t i=0;i<actual_lengths.size();++i)if(reference[2*i].sequence.size()!=static_cast<std::size_t>(actual_lengths[i])||reference[2*i+1].sequence.size()!=static_cast<std::size_t>(actual_lengths[i]))throw std::runtime_error("Reference template length changed");
    std::cout<<"\n Successfully validated the reference genome layout "<<std::endl;

    /*  Before damage is  placed on any cells we might want to insert mutations semi-randomly into the population.

    */
    std::vector<std::string>& sdd_paths = parameters.get_sddfile_path();                          
    std::unordered_map<std::size_t,std::vector<double>> line_weights_in_cell_files; // selected SDD cells only
    if (parameters.get_number_of_cells_to_mutate()>parameters.get_num_of_cells_in_sample())
        throw std::runtime_error("number_of_cells_to_mutate exceeds number_of_cells_in_sample");
    std::vector<std::vector<double>> line_weights_in_cell_filesX{static_cast<size_t>(parameters.get_number_of_cells_to_mutate())};
    const std::string mutationFile = *parameters.get_output_directory()+"/mutations.txt";
    std::ostringstream oss1;
    oss1 << "Mutation file open at " << static_cast<const void*>(&mutationFile) << "."<<std::endl;
    const std::string beginMutationRun = oss1.str();
    clearFile(mutationFile);
    report_mutations(mutationFile, beginMutationRun);
    if(mutations_enabled){
        std::cout<<"\n ----- Adding mutations to cells according to parameters -----"<<std::endl;
        for(int i=0; i<parameters.get_number_of_cells_to_mutate(); i++){
            radiseq::check_interrupted();
            //std::cout<<"\nCell: "<< i+1 <<std::endl;
            std::string fastaFileNameX = "/Mutated_cell_" + std::to_string(i+1) + ".fa";
            auto* records=edit_maps ? &genomes[fastaFileNameX.substr(1)] : nullptr;
            line_weights_in_cell_filesX[i] = buildMutatedCellGenome_from_MM(tempFolderPath, fastaFileNameX, mutationFile, reference, ref_seq_length, parameters,records);
            if(records) {
                std::size_t pieces=0,bases=0;
                for(const auto& record:*records) {pieces+=record.sequence.piece_count();bases+=record.sequence.size();}
                std::cout<<"Mutation edit map: "<<fastaFileNameX.substr(1)<<" records="<<records->size()<<" pieces="<<pieces<<" logical_bases="<<bases<<'\n';
            }
        }
    }
    // std::cout<<"check1"<<std::endl;
    std::ostringstream oss2;
    oss2 << "Mutation file closed at " << static_cast<const void*>(&mutationFile) << "."<<std::endl;
    const std::string endMutationRun = oss2.str();
    report_mutations(mutationFile, endMutationRun);


    // Select distinct biological cells, not distinct FASTA filenames. Several
    // undamaged cells may deliberately share the same reference template.
    const int population=parameters.get_num_of_cells_in_sample();
    const int requested=parameters.get_num_of_cells_to_sequence();
    const int damaged_population=std::min(SDDdata.get_num_of_exposures(),population);
    std::vector<int> selected_cells;
    selected_cells.reserve(requested);
    std::unordered_set<int> selected_ids;
    selected_ids.reserve(requested);
    while(selected_cells.size()<static_cast<std::size_t>(requested)) {
        const int id=rng::rand_int(1,population);
        if(selected_ids.insert(id).second) selected_cells.push_back(id);
    }
    report_selected_cell_ids=selected_cells;
    std::vector<std::size_t> damaged_ids;
    for(int id:selected_cells) if(id<=damaged_population) damaged_ids.push_back(static_cast<std::size_t>(id-1));
    std::sort(damaged_ids.begin(),damaged_ids.end());

    // Flat cell tasks: one run-wide pool, no nested teams or worker waits.
    const auto damaged=damaged_ids.size();
    if(damaged) {
        std::cout<<"\n ----- Building damaged genomes of the irradiated cells ----- \n";
        const auto lanes=std::max<std::size_t>(1,std::min<std::size_t>(pool.size(),nThreads_User));
        const bool sdd_maps=parameters.get_pipeline_config().sdd_edit_maps;
        const bool adjust=parameters.get_adjust_damages_with_actual_dose();
        const std::uint32_t seed=parameters.get_random_seed()?parameters.get_random_seed():(adjust?std::random_device{}():0);
        for(std::size_t first=0;first<damaged;) {
            const auto count=std::min(lanes,damaged-first);
            // Wait on every submitted task even if submission, parsing or
            // publication throws; reference and input data must remain alive.
            struct Batch {
                std::vector<std::future<radiseq::SddGenome>> jobs;
                ~Batch(){for(auto& job:jobs) if(job.valid()) job.wait();}
            } batch;
            batch.jobs.reserve(count);
            for(std::size_t j=0;j<count;++j) batch.jobs.emplace_back(pool.submit([&,cell=damaged_ids[first+j]]{
                radiseq::check_interrupted();
                auto damage=SDDdata.read_exposure(sdd_paths,cell,adjust,seed);
                for(const auto& group:damage)for(const auto& site:group)radiseq::validate_damage_bounds(actual_lengths,site.first,site.second);
                auto result=radiseq::build_sdd_edit_map(reference,damage);
                if(!sdd_maps) radiseq::write_genome_fasta(tempFolderPath+"/Damaged_cell_"+std::to_string(cell+1)+".fa",result.records);
                return result;
            }));
            // Publish in cell-index order; each task only reads shared reference.
            for(std::size_t j=0;j<count;++j) {
                auto result=batch.jobs[j].get();
                const auto cell=damaged_ids[first+j];
                const auto name="Damaged_cell_"+std::to_string(cell+1)+".fa";
                std::size_t bases=0,pieces=0;
                for(const auto& record:result.records) {bases+=record.sequence.size();pieces+=record.sequence.piece_count();}
                std::cout<<"SDD edit map: "<<name<<" records="<<result.records.size()<<" pieces="<<pieces
                         <<" logical_bases="<<bases<<" ignored_sites="<<result.ignored_sites<<'\n';
                if(result.ignored_sites)
                    std::cerr<<"WARNING: "<<result.ignored_sites<<" SDD sites outside corresponding reference chromosome ignored\n";
                line_weights_in_cell_files[cell]=std::move(result.weights);
                if(sdd_maps) genomes.emplace(name,std::move(result.records));
                std::cout<<"\n Built damage genomes of "<<first+j+1<<" cells \n";
            }
            first+=count;
        }
        std::cout<<"\n Building of all the damaged cell genomes is now complete \n";
    } else if(from_sdd) std::cout<<"\n No sampled SDD-damaged cells; using undamaged reference for non-mutated cells.\n";
    // Template owner stays alive through all ART tasks.
    //-------------- Stage 4: Integrating ART pipeline -----------------//
    
    // Keep output order aligned with sampled biological IDs.
    std::vector<std::string> cellGenomes_to_be_sequenced;
    std::vector<std::vector<double>> line_weights_in_cell_to_seq;
    for(int cell_id:selected_cells) {
        if(cell_id<=damaged_population) {
            cellGenomes_to_be_sequenced.push_back("Damaged_cell_"+std::to_string(cell_id)+".fa");
            line_weights_in_cell_to_seq.push_back(line_weights_in_cell_files.at(static_cast<std::size_t>(cell_id-1)));
        } else if(mutations_enabled && cell_id<=parameters.get_number_of_cells_to_mutate()) {
            cellGenomes_to_be_sequenced.push_back("Mutated_cell_"+std::to_string(cell_id)+".fa");
            line_weights_in_cell_to_seq.push_back(line_weights_in_cell_filesX[cell_id-1]);
        } else {
            cellGenomes_to_be_sequenced.push_back("Undamaged_cell.fa");
            line_weights_in_cell_to_seq.push_back(ref_chrm_weights);
        }
    }

    // The generated FASTAs now exist; do not count their space again.
    // For single-cell, use exact reference bases and generated FASTA logical
    // sizes (including headers/padding) as an upper estimate for altered cells.
    long double read_target=nominal_reads;
    if (!is_bulk) {
        long double bytes=0;
        std::size_t records=0;
        for (std::size_t i=0;i<cellGenomes_to_be_sequenced.size();++i) {
            if (cellGenomes_to_be_sequenced[i]=="Undamaged_cell.fa") bytes+=2.0L*ref_seq_length;
            else if(const auto it=genomes.find(cellGenomes_to_be_sequenced[i]);it!=genomes.end()) {
                for(const auto& record:it->second) bytes+=record.sequence.size();
            }
            else bytes+=std::filesystem::file_size(std::filesystem::path(tempFolderPath)/cellGenomes_to_be_sequenced[i]);
            records+=line_weights_in_cell_to_seq[i].size()/2;
        }
        read_target=estimateReadCount(parameters.get_total_read_coverage()*0.5/
            parameters.get_num_of_cells_to_sequence(),bytes,parameters.get_read_length(),
            parameters.get_paired_end_sequencing(),false,records);
    }
    checkStorageSize(output_directory,estimateStorage(0,0,0,read_target,parameters.get_read_length()),
        "FASTQ output only");

    // Perfrom single-cell or bulk-cell sequencing as required
    if (*parameters.get_sequencing_mode() == "single"){
        std::cout<<"\n ----- Initiating Single-cell sequencing of "<<parameters.get_num_of_cells_to_sequence()<<" cells -----"<<std::endl;
        single_cell_sequencing(parameters, cellGenomes_to_be_sequenced,&genomes,&pool);
        std::cout<<"\n Single-cell sequencing of cells are now complete. You can find the sequenced FASTQ files in the output folder: "<<output_directory<<"\n";
    }else{                                                                                                      // If not single, then the other option is only bulk
        std::cout<<"\n ----- Initiating Bulk-cell sequencing of "<<parameters.get_num_of_cells_to_sequence()<<" cells -----"<<std::endl;
        bulk_cell_sequencing(parameters, cellGenomes_to_be_sequenced, line_weights_in_cell_to_seq, ref_seq_length,&genomes,&pool);
        std::cout<<"\n Bulk-cell sequencing of cells are now complete. You can find the sequenced FASTQ files in the output folder: \""<<output_directory<<"\"\n\n";
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();                                                  // Get the ending time of the run (for run time calculation)                                                                                          // Finding the end time of the run
   
    // Make the summary report of the run if specified
    if (parameters.get_summary_report()){
        std::chrono::duration<double> duration = end_time - start_time;
        report_cpu_time_used = std::chrono::duration_cast<std::chrono::minutes>(duration).count();              // Convert the duration to minutes
        report_parameterFileName = user_parameter_file;
        report_ref_seq_length = ref_seq_length;
        report_GC_content = average_GC_content;
        generate_run_summaryReport(parameters, SDDdata);
    }

    // Publication is last; transaction owns scratch and staged outputs.
    commit_run();
    return EXIT_SUCCESS;
} catch (const std::exception& error) {
    std::cerr << "\nERROR: " << error.what() << '\n';
    return EXIT_FAILURE;
}
