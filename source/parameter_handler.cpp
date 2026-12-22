#include "parameter_handler.h"
#include "fileio.h"
#include "support_functions.h"
#include "random_generator.h"

#include <iostream>
#include <string>
#include <algorithm>
#include <cmath>
#include <cctype>
#include <stdexcept>
#include <filesystem>

// Default constructor
NGSParameters::NGSParameters(){
    default_parameter_file_name = "/NGSDefaultParameters.txt";
    reference_genome_file_name = "/Human_reference_genome.fa";
    list_sequencers = {"HiSeq1000","HiSeq2000","HiSeq2500_v125","HiSeq2500_v150","HiSeqX","NovaSeq6000","Test","Custom"};
    list_read_lengths = {100, 100, 125, 150, 150, 151, 5};
    list_r1_quality_profiles = {"HiSeq1000_R1.txt","HiSeq2000_R1.txt","HiSeq2500_v125_R1.txt","HiSeq2500_v150_R1.txt","HiSeqX_R1.txt","NovaSeq6000_R1.txt","test_R1.txt"};
    list_r2_quality_profiles = {"HiSeq1000_R2.txt","HiSeq2000_R2.txt","HiSeq2500_v125_R2.txt","HiSeq2500_v150_R2.txt","HiSeqX_R2.txt","NovaSeq6000_R2.txt","test_R2.txt"};
}



//--------------------------------------------------------------------------------------------
// This function takes user-specified input file as argument and process the file
//--------------------------------------------------------------------------------------------
void NGSParameters::process_parameterFile(const std::string* parameterfile, NGSParameters& parameter,
                                          std::string* dataPath) {
    // Parameter file is mandatory; an SDD is required only for SDD-driven runs.
    if (!checkFileExists(parameterfile)) {
        std::cerr << "\n ERROR: Unable to read the parameter file : " << *parameterfile << '\n';
        exit(EXIT_FAILURE);
    } else {
        std::cout << "\n Successfully read the parameter file: " << *parameterfile << '\n';
    }

    dataFolderPath = *dataPath;
    if (!checkFolderExists(dataFolderPath.c_str())) { // Check if the environment variable set by the
                                                      // user is pointing to the right directory
        std::cerr << "\n ERROR: Unable to find the environment variable \"RADISEQ_DATA_DIR\" path "
                     "correctly. The path provided is "
                  << dataFolderPath << "\n";
        exit(EXIT_FAILURE);
    }
    // Defining data filenames w.r.t the variable dataFolderPath
    default_parameter_file = dataFolderPath + default_parameter_file_name;
    reference_genome_file = dataFolderPath + reference_genome_file_name;

    // The main file chooses the protocol. set_parameters remembers its keys
    // so protocol defaults cannot overwrite them when loaded later. A user
    // INDUCE overlay, when supplied, has the last word on model settings.
    induce_config.fragment_path = dataFolderPath + "/FragmentSizeDist_induceSeq.txt";
    induce_config.probability_path = dataFolderPath + "/induce_seq_probability_of_sequencing.csv";
    readParameterFile(&default_parameter_file,
                      parameter); // Read default parameter file first to set default parameter values
    source = ParamSource::main_user;
    readParameterFile(parameterfile, parameter);
    source = ParamSource::normal;
    resolve_protocol();
    if (induce_config.enabled) {
        const auto path = dataFolderPath + "/InduceSeqDefaultParameters.txt";
        if (!checkFileExists(&path))
            throw std::runtime_error("Missing INDUCE-seq default parameters: " + path);
        source = ParamSource::induce_default;
        readParameterFile(&path, parameter);
        if (!induce_config.parameter_path.empty()) {
            const auto custom = induce_config.parameter_path;
            if (!checkFileExists(&custom))
                throw std::runtime_error("Missing INDUCE-seq parameters: " + custom);
            source = ParamSource::induce_user;
            readParameterFile(&custom, parameter);
        }
        source = ParamSource::normal;
        if (!induce_config.enabled)
            throw std::runtime_error("INDUCE-seq parameter overlay cannot disable INDUCE-seq");
        is_paired_end_seq = false; // INDUCE-seq always emits one read per captured end.
    }

    resolve_models();
    success_parameter(); // Check if provided parameters meet all conditions and if it is appropriate

    requested_seed = random_seed;
    // One recorded, portable nonzero seed for every stochastic phase. A
    // fixed input seed retains the original reproducible streams.
    if (!random_seed) {
        random_seed = std::random_device{}() & 0x7fffffffU;
        if (!random_seed)
            random_seed = 1;
    }
    std::cout << "Effective random seed: " << random_seed << '\n';
    rng::initMutationSeed(random_seed);
    rng::initThreadLocalFixedSeed(random_seed, get_phase_thread_budget());
}
//--------------------------------------------------------------------------------------------



//--------------------------------------------------------------------------------------------
// Global set_parameter function that calls the respective set_parameter functions depending
// on the parameterName passed
//--------------------------------------------------------------------------------------------
void NGSParameters::set_parameters(std::string* paramName, std::string* paramValue) {
    // Canonicalize the two upstream spellings so precedence works for both.
    if (*paramName == "induce_seq_probability_of_sequencing_path")
        *paramName = "probability_of_sequencing_path";
    if (source == ParamSource::main_user)
        main_keys.insert(*paramName);
    if (source == ParamSource::induce_default && main_keys.count(*paramName))
        return;
    if (source == ParamSource::induce_user && main_keys.count(*paramName))
        std::cerr << "WARNING: INDUCE-seq parameter file overrides " << *paramName << '\n';
    assigned_parameters[*paramName] = *paramValue;
    const auto boolean = [&]() {
        auto val = *paramValue;
        std::transform(val.begin(), val.end(), val.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        if (val != "true" && val != "false")
            throw std::invalid_argument("Invalid boolean for " + *paramName);
        return val == "true";
    };
    const auto fraction = [&]() {
        std::size_t end = 0;
        auto val = std::stod(*paramValue, &end);
        if (end != paramValue->size() || !std::isfinite(val) || val < 0 || val > 1)
            throw std::invalid_argument("Invalid probability for " + *paramName);
        return val;
    };
    const auto path = [&]() {
        return *paramValue == "\"\"" || *paramValue == "none" ? std::string{} : *paramValue;
    };
    const auto integer = [&](int low, int high) {
        std::size_t end = 0;
        const auto value = std::stoll(*paramValue, &end);
        if (end != paramValue->size() || value < low || value > high)
            throw std::invalid_argument("Invalid value for " + *paramName);
        return static_cast<int>(value);
    };
    const bool mode_key = *paramName == "sequencing_protocol" || *paramName == "enable_sdd_damage" ||
                          *paramName == "enable_mutagen" || *paramName == "genome_ploidy" ||
                          *paramName == "chromosome_order" || *paramName == "unpaired_chromosomes";
    if (mode_key && (source == ParamSource::induce_default || source == ParamSource::induce_user))
        throw std::invalid_argument("Set simulation mode and genome layout in the main parameter file, "
                                    "not the INDUCE-seq overlay");
    if (*paramName == "sequencing_protocol") {
        auto val = lowercaseString(paramValue);
        if (val == "wgs")
            mode.induce_requested = false;
        else if (val == "induce" || val == "induce-seq")
            mode.induce_requested = true;
        else
            throw std::invalid_argument("sequencing_protocol must be WGS or INDUCE");
        mode.explicit_config = true;
    } else if (*paramName == "enable_sdd_damage") {
        mode.sdd_requested = boolean();
        mode.explicit_config = true;
    } else if (*paramName == "enable_mutagen") {
        mode.mutagen_requested = boolean();
        mode.explicit_config = true;
    } else if (*paramName == "genome_ploidy") {
        mode.ploidy = lowercaseString(paramValue);
        if (mode.ploidy != "haploid" && mode.ploidy != "diploid")
            throw std::invalid_argument("genome_ploidy must be haploid or diploid");
        mode.layout_options = true;
    } else if (*paramName == "chromosome_order") {
        mode.chromosome_order = lowercaseString(paramValue);
        if (mode.chromosome_order != "paired" && mode.chromosome_order != "grouped")
            throw std::invalid_argument("chromosome_order must be paired or grouped");
        mode.layout_options = true;
    } else if (*paramName == "unpaired_chromosomes") {
        mode.unpaired_chromosomes = integer(0, 1000000);
        mode.layout_options = true;
    } else if (*paramName == "induce_seq") {
        const bool value = boolean();
        if (source == ParamSource::induce_user && !value)
            throw std::invalid_argument("INDUCE-seq overlay cannot disable INDUCE-seq");
        induce_config.enabled = value;
    } else if (*paramName == "require_reference_identity")
        strict_reference_identity = boolean();
    else if (*paramName == "sdd_reference_length_policy") {
        const auto val = lowercaseString(paramValue);
        if (val != "exact" && val != "tolerance")
            throw std::invalid_argument("sdd_reference_length_policy must be exact or tolerance");
        exact_sdd_lengths = val == "exact";
    } else if (*paramName == "generate_reads")
        induce_config.generate_reads = boolean();
    else if (*paramName == "compress_output")
        induce_config.compress_output = boolean();
    else if (*paramName == "output_dsbs")
        induce_config.output_dsbs = boolean();
    else if (*paramName == "output_sequenced_dsbs")
        induce_config.output_sequenced_dsbs = boolean();
    else if (*paramName == "remove_strands_with_SSBs")
        induce_config.remove_strands_with_ssbs = boolean();
    else if (*paramName == "DSB_threshold_in_bp")
        induce_config.dsb_threshold = integer(0, 1000000);
    else if (*paramName == "P5_adapter_length")
        induce_config.p5_length = integer(0, 1000000);
    else if (*paramName == "P7_adapter_sequence") {
        induce_config.p7_adapter = path();
        for (char& c : induce_config.p7_adapter) {
            c = std::toupper(static_cast<unsigned char>(c));
            if (std::string("ACGTNI").find(c) == std::string::npos)
                throw std::invalid_argument("Invalid P7 adapter base");
        }
    } else if (*paramName == "maximum_overlap_fragment_generation")
        induce_config.max_overlap = fraction();
    else if (*paramName == "probability_of_sequencing_multiplier")
        induce_config.keep_probability = fraction();
    else if (*paramName == "dsb_end_fragment_size_distribution_path")
        induce_config.fragment_path =
            *paramValue == "default" ? dataFolderPath + "/FragmentSizeDist_induceSeq.txt" : path();
    else if (*paramName == "probability_of_sequencing_path")
        induce_config.probability_path =
            *paramValue == "default" ? dataFolderPath + "/induce_seq_probability_of_sequencing.csv"
                                     : path();
    else if (*paramName == "induce_seq_genome_fasta_path")
        induce_config.cache_path = path();
    else if (*paramName == "induce_seq_parameters_path")
        induce_config.parameter_path = path();
    else if (*paramName == "fragments_per_job")
        pipeline_config.fragments_per_job = integer(1, 65536);
    else if (*paramName == "segment_queue_capacity")
        pipeline_config.segment_queue_capacity = integer(1, 64);
    else if (*paramName == "segment_memory_budget_mib")
        pipeline_config.segment_memory_budget_mib = integer(0, 1048576);
    else if (*paramName == "work_queue_capacity")
        pipeline_config.work_queue_capacity = integer(0, 1024);
    else if (*paramName == "output_queue_capacity")
        pipeline_config.output_queue_capacity = integer(0, 1024);
    else if (*paramName == "max_inflight_blocks")
        pipeline_config.max_inflight_blocks = integer(0, 1024);
    else if (*paramName == "gzip_compression_level")
        pipeline_config.gzip_compression_level = integer(0, 9);
    else if (*paramName == "max_attempts_per_fragment")
        pipeline_config.max_attempts_per_fragment = integer(1, 1000000);
    else if (*paramName == "total_thread_budget")
        pipeline_config.total_thread_budget = integer(0, 1024);
    else if (*paramName == "sdd_edit_maps")
        pipeline_config.sdd_edit_maps = boolean();
    else if (*paramName == "mutation_edit_maps")
        pipeline_config.mutation_edit_maps = boolean();
    else if (*paramName == "preserve_block_order")
        pipeline_config.preserve_block_order = boolean();
    else if (*paramName == "maximum_fraction_failed_fragments") {
        std::size_t end = 0;
        const double value = std::stod(*paramValue, &end);
        if (end != paramValue->size() || !std::isfinite(value) || value < 0 || value >= 1)
            throw std::invalid_argument("Invalid value for " + *paramName);
        pipeline_config.maximum_fraction_failed_fragments = value;
    } else if (*paramName == "random_seed") {
        set_random_seed(paramValue);
    } else if (*paramName == "number_of_threads") {
        set_number_of_threads(paramValue);
    } else if (*paramName == "merge_damages_from_multiple_particles") {
        set_merge_damages_from_particles(paramName, paramValue);
    } else if (*paramName == "number_of_particles_to_merge") {
        set_num_of_particles_to_merge(paramValue);
    } else if (*paramName == "primary_particles_simulated") {
        set_names_of_particles_to_merge(paramValue);
    } else if (*paramName == "sddFilePath") {
        set_sddfile_path(paramValue);
    } else if (*paramName == "adjust_damages_with_actual_dose") {
        set_adjust_damages_with_actual_dose(paramName, paramValue);
    } else if (*paramName == "actual_dose_delivered_data") {
        set_actual_dosefile_path(paramValue);
    } else if (*paramName == "reference_genome_FASTAfile") {
        set_reference_genome(paramName, paramValue);
    } else if (*paramName == "acceptable_difference_in_seq_length_percent") {
        set_max_acceptable_seq_length_difference(paramValue);
    } else if (*paramName == "output_directory_path") {
        set_output_directory(paramValue);
    }
    // else if (*paramName == "DSB_threshold_in_bp"){
    //     set_dsb_threshold(paramValue);
    // }
    else if (*paramName == "illumina_sequencer") {
        set_sequencer(paramValue);
    } else if (*paramName == "custom_read1_quality_profile_path") {
        set_custom_r1_quality_profile_path(paramValue);
    } else if (*paramName == "custom_read2_quality_profile_path") {
        set_custom_r2_quality_profile_path(paramValue);
    } else if (*paramName == "single_or_bulk_sequencing") {
        set_sequencing_mode(paramName, paramValue);
    } else if (*paramName == "number_of_cells_in_sample") {
        set_num_of_cells_in_sample(paramName, paramValue);
    } else if (*paramName == "number_of_cells_to_sequence") {
        set_num_of_cells_to_sequence(paramName, paramValue);
    } else if (*paramName == "read_length") {
        set_read_length(paramValue);
    } else if (*paramName == "total_read_coverage") {
        set_total_read_coverage(paramName, paramValue);
    } else if (*paramName == "coverage_distribution") {
        set_coverage_distribution(paramName, paramValue);
    } else if (*paramName == "degree_of_GC_bias") {
        set_degree_of_GC_bias(paramName, paramValue);
    } else if (*paramName == "bin_size_for_GC_bias_estimation") {
        set_GC_binSize(paramValue);
    } else if (*paramName == "do_paired_end_sequencing") {
        set_paired_end_sequencing(paramName, paramValue);
    } else if (*paramName == "fragment_size_distribution_path") {
        set_fragment_size_distribution_path(paramName, paramValue);
    } else if (*paramName == "min_DNA_fragment_length") {
        set_min_DNA_fragment_length(paramValue);
    } else if (*paramName == "max_DNA_fragment_length") {
        set_max_DNA_fragment_length(paramValue);
    } else if (*paramName == "mode_DNA_fragment_length") {
        set_mode_DNA_fragment_length(paramValue);
    } else if (*paramName == "beta_of_beta_distribution") {
        set_beta_of_beta_distribution(paramName, paramValue);
    } else if (*paramName == "maximum_errors_in_reads") {
        set_max_errors_in_read(paramValue);
    } else if (*paramName == "max_fraction_unknown_bases_in_reads") {
        set_max_fraction_unknown_bases_in_reads(paramName, paramValue);
    } else if (*paramName == "fraction_of_other_oriented_read_pairs") {
        set_fraction_nonFR_read_pairs(paramName, paramValue);
    } else if (*paramName == "read_artifacts_rate") {
        set_read_artifacts_rate(paramName, paramValue);
    } else if (*paramName == "read1_insertion_error_rate") {
        set_insertion_error_rate_read1(paramValue);
    } else if (*paramName == "read1_deletion_error_rate") {
        set_deletion_error_rate_read1(paramValue);
    } else if (*paramName == "read2_insertion_error_rate") {
        set_insertion_error_rate_read2(paramValue);
    } else if (*paramName == "read2_deletion_error_rate") {
        set_deletion_error_rate_read2(paramValue);
    } else if (*paramName == "output_FASTQ_filename_prefix") {
        set_output_fastq_filename_prefix(paramValue);
    } else if (*paramName == "make_summary_report") {
        set_summary_report(paramName, paramValue);
    } else if (*paramName == "structural_variation_frequency") {
        set_structural_variation_frequency(paramName, paramValue);
    } else if (*paramName == "indel_frequency") {
        set_indel_frequency(paramName, paramValue);
    } else if (*paramName == "proportion_long_deletions") {
        set_proportion_long_deletions(paramValue);
    } else if (*paramName == "proportion_balanced_inversions") {
        set_proportion_balanced_inversions(paramValue);
    } else if (*paramName == "proportion_balanced_translocations") {
        set_proportion_balanced_translocations(paramValue);
    } else if (*paramName == "proportion_delins") {
        set_proportion_delins(paramValue);
    } else if (*paramName == "proportion_indels") {
        std::cerr<<"\n WARNING: \"proportion_indels\" is deprecated and ignored.\n"
                 <<" Use \"indel_frequency\" for short indels and "
                 <<"\"proportion_delins\" for Del-Ins structural variants.\n";
    } else if (*paramName == "min_long_deletion_length") {
        set_min_long_deletion_length(paramValue);
    } else if (*paramName == "min_balanced_inversion_length") {
        set_min_balanced_inversion_length(paramValue);
    } else if (*paramName == "min_balanced_translocation_length") {
        set_min_balanced_translocation_length(paramValue);
    } else if (*paramName == "min_delins_length") {
        set_min_delins_length(paramValue);
    } else if (*paramName == "min_indel_length") {
        set_min_indel_length(paramValue);
    } else if (*paramName == "max_long_deletion_length") {
        set_max_long_deletion_length(paramValue);
    } else if (*paramName == "max_balanced_inversion_length") {
        set_max_balanced_inversion_length(paramValue);
    } else if (*paramName == "max_balanced_translocation_length") {
        set_max_balanced_translocation_length(paramValue);
    } else if (*paramName == "max_delins_length") {
        set_max_delins_length(paramValue);
    } else if (*paramName == "max_indel_length") {
        set_max_indel_length(paramValue);
    } else if (*paramName == "number_of_cells_to_mutate") {
        set_number_of_cells_to_mutate(paramValue);
    } else if (*paramName == "number_chromo") {
        set_number_chromo(paramValue);
    } else if (*paramName == "input_mutations_path") {
        set_input_mutations_path(paramValue);
    } else {
        std::cerr<<"\n WARNING: Unrecognized parameter specified : \""<<*paramName<<"\"\n"
        <<" ----- This parameter will be ignored -----\n";
    }
}
//--------------------------------------------------------------------------------------------



//--------------------------------------------------------------------------------------------
// set_parameter functions : They assign parameter values. User-defined values override default
//--------------------------------------------------------------------------------------------
void NGSParameters::set_random_seed(std::string* paramValue){
    random_seed = static_cast<unsigned int>(std::stoi(*paramValue));
}
void NGSParameters::set_number_of_threads(std::string* paramValue){
    if(std::stoi(*paramValue) > 0){                                                           // Set this parameter only if user specified a non-zero +ve value. Else default
        number_of_threads = atoi(paramValue->c_str());                                        // Converting the parameterValue to an int
    }
}
void NGSParameters::set_merge_damages_from_particles(std::string* paramName,std::string* paramValue){
    if(lowercaseString(paramValue) == "true"||lowercaseString(paramValue) == "false"){
        is_merge_damages = (lowercaseString(paramValue) == "true");                           // Gets 1 if "True" or "true"; else 0
    }else{                                                                                    // If user provided unrecognized value format, print help
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \""<<std::boolalpha<<get_merge_damages_from_particles()<<"\" -----\n";
    }
}
void NGSParameters::set_num_of_particles_to_merge(std::string* paramValue){
    if(std::stoi(*paramValue) > 0){                                                           // set this parameter only if user specified a non-zero value. Else default
        num_particles_to_merge = atoi(paramValue->c_str());                                   // Converting the parameterValue to an int
    }
}
void NGSParameters::set_names_of_particles_to_merge(std::string* paramValue){
    stringToVec(',', paramValue, names_of_particles_to_merge);                                // Converting comma seperated list of names to a vector
}
void NGSParameters::set_sddfile_path(std::string* paramValue){
    if(*paramValue=="\"\"" || *paramValue=="none" || *paramValue=="None" || *paramValue=="NONE") {sddfile_path.clear();return;}
    stringToVec(',', paramValue, sddfile_path);                                               // Registering comma seperated SDD paths to a vector
}
void NGSParameters::set_adjust_damages_with_actual_dose(std::string* paramName, std::string* paramValue){
   if(lowercaseString(paramValue) == "true"||lowercaseString(paramValue) == "false"){
        is_adjust_dose = (lowercaseString(paramValue) == "true");                             // Gets 1 if "True" or "true"; else 0
    }else{                                                                                    // If user provided unrecognized value format, print help
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \""<<std::boolalpha<<get_adjust_damages_with_actual_dose()<<"\" -----\n";
    } 
}
void NGSParameters::set_actual_dosefile_path(std::string* paramValue){
    stringToVec(',', paramValue, actual_dosefile_path);                                       // Registering comma seperated actual_dosefile paths to a vector
}
void NGSParameters::set_reference_genome(std::string* paramName, std::string* paramValue){
    int param_len = paramValue->size();
    if(param_len>3 && paramValue->substr(param_len-3) == ".fa"){                              // If only filepath value has minimum three chars, and that three chars are '.fa' at the end
        reference_genome_file = *paramValue;
    }else if(*paramValue == "default"){                                                       // If reading default parameter file, ignore
        return;
    }else{
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: Using Ashkenazi human reference genome -----\n";
    }
}
void NGSParameters::set_max_acceptable_seq_length_difference(std::string* paramValue){
    max_diff_model_Vs_reference = std::stod(*paramValue);
}
void NGSParameters::set_output_directory(std::string* paramValue){
    output_directory = *paramValue;
}
void NGSParameters::set_input_mutations_path(std::string* paramValue){
    input_mutations_path = *paramValue;
    if (input_mutations_path == "none" || input_mutations_path == "None" || input_mutations_path == "NONE" || input_mutations_path == "\"\"") input_mutations_path.clear();
}
//void NGSParameters::set_dsb_threshold(std::string* paramValue){
//    dsb_threshold = std::stoi(*paramValue);
//}
void NGSParameters::set_sequencer(std::string* paramValue){
    sequencer = *paramValue;
}
void NGSParameters::set_read_length(std::string* paramValue){                                 // This parameter is automatically set based on the user provided sequencer
    int tmp = std::stoi(*paramValue);                                                         // Converting the parameterValue to an int
    if(tmp > 0){                                                                              // set this parameter only if user specified a non-zero value. Else default
        read_length = tmp;
    }else{
        read_length = 0;                                                                      // Set to default
    }
}
void NGSParameters::set_read_length(int paramValue){                                          // Function overload for integer argument
    read_length = paramValue;
}
void NGSParameters::set_read_quality_profiles(int sequencer_index){
    r1_quality_profile = dataFolderPath+"/"+list_r1_quality_profiles[sequencer_index];
    r2_quality_profile = dataFolderPath+"/"+list_r2_quality_profiles[sequencer_index];
    if(!checkFileExists(&r1_quality_profile)){
        std::cerr<<"\n ERROR: Invalid RADISEQ_DATA_DIR or Missing files\n"
                 <<" The read quality files cannot be found at "<<dataFolderPath<<"\n";
        exit(EXIT_FAILURE);
    }
}
void NGSParameters::set_custom_r1_quality_profile_path(std::string* paramValue){
    path_to_custom_r1_quality_profile = *paramValue;
}
void NGSParameters::set_custom_r2_quality_profile_path(std::string* paramValue){
    path_to_custom_r2_quality_profile = *paramValue;
}
void NGSParameters::set_custom_read_quality_profiles(){
    r1_quality_profile = path_to_custom_r1_quality_profile;
    r2_quality_profile = is_paired_end_seq ? path_to_custom_r2_quality_profile : "";
    if(!checkFileExists(&r1_quality_profile)){
        std::cerr<<"\n ERROR: Invalid file path or Missing files\n"
                 <<" The read quality file cannot be found at "<<path_to_custom_r1_quality_profile<<"\n";
        exit(EXIT_FAILURE);
    }
    if(!r2_quality_profile.empty() && !checkFileExists(&r2_quality_profile)){
        std::cerr<<"\n ERROR: Invalid file path or Missing files\n"
                 <<" The read quality file cannot be found at "<<path_to_custom_r2_quality_profile<<"\n";
        exit(EXIT_FAILURE);
    }
}
void NGSParameters::set_sequencing_mode(std::string* paramName, std::string* paramValue){
    if(lowercaseString(paramValue) == "single"||lowercaseString(paramValue) == "bulk"){
        sequencing_mode = lowercaseString(paramValue);                                        // Gets 'single' or 'bulk' depending on the user provided sequencing mode
    }else{                                                                                    // If user provided unrecognized value format, print help
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"single\" -----\n";
    }
}
void NGSParameters::set_num_of_cells_in_sample(std::string* paramName, std::string* paramValue){
    if(std::stoi(*paramValue) > 0){
        num_of_cells_in_sample = std::stoi(*paramValue);
    }else{
        help_parameter(paramName);
    }
}
void NGSParameters::set_num_of_cells_to_sequence(std::string* paramName, std::string* paramValue){
    if(std::stoi(*paramValue) > 0){
        num_of_cells_to_sequence = std::stoi(*paramValue);
    }else{
        help_parameter(paramName);
    }
}
void NGSParameters::set_total_read_coverage(std::string* paramName, std::string* paramValue){
    if(std::stod(*paramValue) > 0){
        total_read_coverage = std::stod(*paramValue);
    }else{
        help_parameter(paramName);
    }
}
void NGSParameters::set_coverage_distribution(std::string* paramName, std::string* paramValue){
    if(lowercaseString(paramValue) == "uniform"||lowercaseString(paramValue) == "mda"){
        coverage_distribution = lowercaseString(paramValue);                                   // Gets 'uniform' or 'mda' depending on the user provided coverage distribution
    }else{                                                                                     // If user provided unrecognized value format, print help
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"Uniform\" -----\n";
    }
}
void NGSParameters::set_degree_of_GC_bias(std::string* paramName, std::string* paramValue){
    try{
        degree_of_GC_bias = std::abs(std::stod(*paramValue));
    }catch(...){                                                                               // Error if provided value is not a number
        help_parameter(paramName);
    }
}
void NGSParameters::set_GC_binSize(std::string* paramValue){
    GC_binSize = std::stoi(*paramValue);
}
void NGSParameters::set_paired_end_sequencing(std::string* paramName, std::string* paramValue){
    if(lowercaseString(paramValue) == "true"||lowercaseString(paramValue) == "false"){
        is_paired_end_seq = (lowercaseString(paramValue) == "true");                           // Gets 1 if "True" or "true"; else 0
    }else{                                                                                     // If user provided unrecognized value format, print help
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"True\" -----\n";
    }
}
void NGSParameters::set_fragment_size_distribution_path(std::string* paramName, std::string* paramValue){
    fragment_size_distribution_path = *paramValue;
}
void NGSParameters::set_is_fragment_distribution_from_file(){
    is_fragment_size_distribution = true;
}
void NGSParameters::set_min_DNA_fragment_length(std::string* paramValue){
    min_DNA_fragment_length = std::stoi(*paramValue);
}
void NGSParameters::set_max_DNA_fragment_length(std::string* paramValue){
    max_DNA_fragment_length = std::stoi(*paramValue);
}
void NGSParameters::set_mode_DNA_fragment_length(std::string* paramValue){
    mode_DNA_fragment_length = std::stod(*paramValue);
}
void NGSParameters::set_beta_of_beta_distribution(std::string* paramName, std::string* paramValue){
    if(std::stod(*paramValue) > 1.0){
        beta_of_beta_distribution = std::stod(*paramValue);
    }else{
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"4.5\" -----\n";
    }
}
void NGSParameters::set_max_errors_in_read(std::string* paramValue){
    max_errors_in_read = std::stoi(*paramValue);
}
void NGSParameters::set_max_fraction_unknown_bases_in_reads(std::string* paramName, std::string* paramValue){
    if(std::stod(*paramValue) >= 0.0 && std::stod(*paramValue) <= 1.0){
        max_fraction_unknown_bases_in_reads = std::stod(*paramValue);
    }else{
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"1.0\" -----\n";
    }
}
void NGSParameters::set_N_threshold_in_reads(int read_length, double max_fraction_unknown_bases_in_reads){
    N_threshold_in_reads = round(read_length*max_fraction_unknown_bases_in_reads);
}
void NGSParameters::set_fraction_nonFR_read_pairs(std::string* paramName, std::string* paramValue){
    if(std::stod(*paramValue) >= 0.0 && std::stod(*paramValue) <= 1.0){
        fraction_nonFR_read_pairs = std::stod(*paramValue);
    }else{
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"0.0\" -----\n";
    }
}
void NGSParameters::set_read_artifacts_rate(std::string* paramName, std::string* paramValue){
    if(std::stod(*paramValue) >= 0.0 && std::stod(*paramValue) <= 1.0){
        read_artifacts_rate = std::stod(*paramValue);
    }else{
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"0.0\" -----\n";
    }
}
void NGSParameters::set_insertion_error_rate_read1(std::string* paramValue){
    r1_insError_rate = std::stod(*paramValue);
}
void NGSParameters::set_deletion_error_rate_read1(std::string* paramValue){
    r1_delError_rate = std::stod(*paramValue);
}
void NGSParameters::set_insertion_error_rate_read2(std::string* paramValue){
    r2_insError_rate = std::stod(*paramValue);
}
void NGSParameters::set_deletion_error_rate_read2(std::string* paramValue){
    r2_delError_rate = std::stod(*paramValue);
}
void NGSParameters::set_output_fastq_filename_prefix(std::string* paramValue){
    fastq_filename_prefix = *paramValue;
}
void NGSParameters::set_summary_report(std::string* paramName, std::string* paramValue){
    if(lowercaseString(paramValue) == "true"||lowercaseString(paramValue) == "false"){
        is_summary_report = (lowercaseString(paramValue) == "true");                           // Gets 1 if "True" or "true"; else 0
    }else{                                                                                     // If user provided unrecognized value format, print help
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"True\" -----\n";
    }
}
void NGSParameters::set_structural_variation_frequency(std::string* paramName, std::string* paramValue){
    if(std::stod(*paramValue) >= 0.0){
        structural_variation_frequency = std::stod(*paramValue);
    }else{
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"0.0\" -----\n";
    }
}
void NGSParameters::set_indel_frequency(std::string* paramName, std::string* paramValue){
    if(std::stod(*paramValue) >= 0.0){
        indel_frequency = std::stod(*paramValue);
    }else{
        help_parameter(paramName);
        std::cerr<<" ----- Setting \""<<*paramName<<"\" to its default value: \"0.0\" -----\n";
    }
}
void NGSParameters::set_proportion_long_deletions(std::string* paramValue){
    proportion_long_deletions = std::stod(*paramValue);
}
void NGSParameters::set_proportion_balanced_inversions(std::string* paramValue){
    proportion_balanced_inversions = std::stod(*paramValue);
}
void NGSParameters::set_proportion_balanced_translocations(std::string* paramValue){
    proportion_balanced_translocations = std::stod(*paramValue);
}
void NGSParameters::set_proportion_delins(std::string* paramValue){
    proportion_delins = std::stod(*paramValue);
}
void NGSParameters::set_min_long_deletion_length(std::string* paramValue){
    min_long_deletion_length = std::stoi(*paramValue);
}
void NGSParameters::set_max_long_deletion_length(std::string* paramValue){
    max_long_deletion_length = std::stoi(*paramValue);
}
void NGSParameters::set_min_balanced_inversion_length(std::string* paramValue){
    min_balanced_inversion_length = std::stoi(*paramValue);
}
void NGSParameters::set_max_balanced_inversion_length(std::string* paramValue){
    max_balanced_inversion_length = std::stoi(*paramValue);
}
void NGSParameters::set_min_balanced_translocation_length(std::string* paramValue){
    min_balanced_translocation_length = std::stoi(*paramValue);
}
void NGSParameters::set_max_balanced_translocation_length(std::string* paramValue){
    max_balanced_translocation_length = std::stoi(*paramValue);
}
void NGSParameters::set_min_delins_length(std::string* paramValue){
    min_delins_length = std::stoi(*paramValue);
}
void NGSParameters::set_max_delins_length(std::string* paramValue){
    max_delins_length = std::stoi(*paramValue);
}
void NGSParameters::set_min_indel_length(std::string* paramValue){
    min_indel_length = std::stoi(*paramValue);
}
void NGSParameters::set_max_indel_length(std::string* paramValue){
    max_indel_length = std::stoi(*paramValue);
}
void NGSParameters::set_number_of_cells_to_mutate(std::string* paramValue){
    number_of_cells_to_mutate = std::stoi(*paramValue);
    if (number_of_cells_to_mutate<0) throw std::invalid_argument("number_of_cells_to_mutate must be nonnegative");
}
void NGSParameters::set_number_chromo(std::string* paramValue){
    number_chromo = std::stoi(*paramValue);
}
//--------------------------------------------------------------------------------------------



//--------------------------------------------------------------------------------------------
// get_parameter functions : They return the parameter values that are set
//--------------------------------------------------------------------------------------------
unsigned int NGSParameters::get_random_seed(){
    return(random_seed);
}
int NGSParameters::get_number_of_threads(){
    return(number_of_threads);
}
bool NGSParameters::get_merge_damages_from_particles(){
    return(is_merge_damages);
}
int NGSParameters::get_num_of_particles_to_merge(){
    return(num_particles_to_merge);
} 
const std::vector<std::string>* NGSParameters::get_names_of_particles_to_merge(){
    return(&names_of_particles_to_merge);
}
std::vector<std::string>& NGSParameters::get_sddfile_path(){
    return(sddfile_path);
}
bool NGSParameters::get_adjust_damages_with_actual_dose(){
    return(is_adjust_dose);
}
const std::vector<std::string>* NGSParameters::get_actual_dosefile_path(){
    return(&actual_dosefile_path);
}
const std::string* NGSParameters::get_reference_genome(){
    return(&reference_genome_file);
}
double NGSParameters::get_max_acceptable_seq_length_difference(){
    return(max_diff_model_Vs_reference);
}
const std::string* NGSParameters::get_output_directory(){
    return(&output_directory);
}
const std::string* NGSParameters::get_input_mutations_path(){
    return(&input_mutations_path);
}
//int NGSParameters::get_dsb_threshold(){
//    return(dsb_threshold);
//}
const std::string* NGSParameters::get_sequencer(){
    return(&sequencer);
}
int NGSParameters::get_read_length(){
    return(read_length);
}
const std::string* NGSParameters::get_r1_quality_profile(){
    return(&r1_quality_profile);
}
const std::string* NGSParameters::get_r2_quality_profile(){
    return(&r2_quality_profile);
}
const std::string* NGSParameters::get_custom_r1_quality_profile_path(){
    return(&path_to_custom_r1_quality_profile);
}
const std::string* NGSParameters::get_custom_r2_quality_profile_path(){
    return(&path_to_custom_r2_quality_profile);
}
const std::string* NGSParameters::get_sequencing_mode(){
    return(&sequencing_mode);
}
int NGSParameters::get_num_of_cells_in_sample(){
    return(num_of_cells_in_sample);
}
int NGSParameters::get_num_of_cells_to_sequence(){
    return(num_of_cells_to_sequence);
}
double NGSParameters::get_total_read_coverage(){
    return(total_read_coverage);
}
const std::string* NGSParameters::get_coverage_distribution(){
    return(&coverage_distribution);
}
double NGSParameters::get_degree_of_GC_bias(){
    return(degree_of_GC_bias);
}
int NGSParameters::get_GC_binSize(){
    return(GC_binSize);
}
bool NGSParameters::get_paired_end_sequencing(){
    return(is_paired_end_seq);
}
const std::string* NGSParameters::get_fragment_size_distribution_path(){
    return(&fragment_size_distribution_path);
}
bool NGSParameters::get_is_fragment_distribution_from_file(){
    return(is_fragment_size_distribution);
}
int NGSParameters::get_min_DNA_fragment_length(){
    return(min_DNA_fragment_length);
}
int NGSParameters::get_max_DNA_fragment_length(){
    return(max_DNA_fragment_length);
}
double NGSParameters::get_mode_DNA_fragment_length(){
    return(mode_DNA_fragment_length);
}
double NGSParameters::get_beta_of_beta_distribution(){
    return(beta_of_beta_distribution);
}
int NGSParameters::get_max_errors_in_read(){
    return(max_errors_in_read);
}
double NGSParameters::get_max_fraction_unknown_bases_in_reads(){
    return(max_fraction_unknown_bases_in_reads);
}
int NGSParameters::get_N_threshold_in_reads(){
    return(N_threshold_in_reads);
}
double NGSParameters::get_fraction_nonFR_read_pairs(){
    return(fraction_nonFR_read_pairs);
}
double NGSParameters::get_read_artifacts_rate(){
    return(read_artifacts_rate);
}
double NGSParameters::get_insertion_error_rate_read1(){
    return(r1_insError_rate);
}
double NGSParameters::get_deletion_error_rate_read1(){
    return(r1_delError_rate);
}
double NGSParameters::get_insertion_error_rate_read2(){
    return(r2_insError_rate);
}
double NGSParameters::get_deletion_error_rate_read2(){
    return(r2_delError_rate);
}
const std::string* NGSParameters::get_output_fastq_filename_prefix(){
    return(&fastq_filename_prefix);
}
bool NGSParameters::get_summary_report(){
    return(is_summary_report);
}
double NGSParameters::get_structural_variation_frequency(){
    return(structural_variation_frequency);
}
double NGSParameters::get_indel_frequency(){
    return(indel_frequency);
}
double NGSParameters::get_proportion_long_deletions(){
    return(proportion_long_deletions);
}
double NGSParameters::get_proportion_balanced_inversions(){
    return(proportion_balanced_inversions);
}
double NGSParameters::get_proportion_balanced_translocations(){
    return(proportion_balanced_translocations);
}
double NGSParameters::get_proportion_delins(){
    return(proportion_delins);
}
int NGSParameters::get_min_long_deletion_length(){
    return(min_long_deletion_length);
}
int NGSParameters::get_min_balanced_inversion_length(){
    return(min_balanced_inversion_length);
}
int NGSParameters::get_min_balanced_translocation_length(){
    return(min_balanced_translocation_length);
}
int NGSParameters::get_min_delins_length(){
    return(min_delins_length);
}
int NGSParameters::get_min_indel_length(){
    return(min_indel_length);
}
int NGSParameters::get_max_long_deletion_length(){
    return(max_long_deletion_length);
}
int NGSParameters::get_max_balanced_inversion_length(){
    return(max_balanced_inversion_length);
}
int NGSParameters::get_max_balanced_translocation_length(){
    return(max_balanced_translocation_length);
}
int NGSParameters::get_max_delins_length(){
    return(max_delins_length);
}
int NGSParameters::get_max_indel_length(){
    return(max_indel_length);
}
int NGSParameters::get_number_of_cells_to_mutate(){
    return(number_of_cells_to_mutate);
}
int NGSParameters::get_number_chromo(){
    return(number_chromo);
}
//--------------------------------------------------------------------------------------------




//--------------------------------------------------------------------------------------------
// This function will print help message for every parameter
//--------------------------------------------------------------------------------------------
void NGSParameters::help_parameter(std::string* paramName){
    std::cerr<<"\n WARNING: Unrecognizable/inappropriate value specified for parameter : \""<<*paramName<<"\"\n";
    if (*paramName == "merge_damages_from_multiple_particles"){
        std::cerr<<" This parameter should be set \"True\" or \"False\" "
        <<"to specify whether or not you wish to combine damages from multiple primary particles into a single genome\n";
    }
    else if (*paramName == "number_of_particles_to_merge"){
        std::cerr<<" This parameter should be set to a non-zero positive integer number "
        <<"if you wish to merge damages from multiple primary particles (from multiple SDD files) into a single genome\n";
    }
    else if (*paramName == "primary_particles_simulated"){
        std::cerr<<" Comma seperated list of names of primary particles (strings) that introduced  "
        <<"the damages that are going to be combined into a single genome.\n Specify one name, if there is only one primary (optional)\n";
    }
    else if (*paramName == "sddFilePath"){
        std::cerr<<" You MUST specify the path to the SDD file. If you wish to combine damages from multiple SDD file into a single genome, \n"
        <<" then provide a comma seperated list of paths, in the same order in which their relative_dose_contributions are specified \n";
    }
    else if (*paramName == "adjust_damages_with_actual_dose"){
        std::cerr<<" This parameter should be set \"True\" or \"False\" "
        <<"to specify whether or not you wish to adjust the number of DNA damages with the actual dose delivered \n"
        <<" If True, you must provide the actual dose delivered data in each exposure in a single file in order\n";
    }
    else if (*paramName == "actual_dose_delivered_data"){
        std::cerr<<" Specify the path to the file containing actual dose delivered (in Gy) in each run/exposure. \n"
        <<" If there are more than one SDD file corresponding to different primary particle simulations, \n"
        <<" then, provice a comma seperated list of paths in the same order as the respective SDD file \n";
    }
    else if (*paramName == "reference_genome_FASTAfile"){
        std::cerr<<" Specify the path to the FASTA file with the reference genome. \n"
        <<" Specified reference genome must be in a valid FASTA file ending with '.fa' extension. \n"
        <<" If not specified, the default Ashkenazi human reference genome will be used\n";
    }
    else if (*paramName == "illumina_sequencer"){
        std::cerr<<" Specify the name of the Illumina sequencer to be used for sequencing. \n"
        <<" The name of the sequencer has to match one of the buil-in sequencer profiles. \n"
        <<" Built-in sequencers: HiSeq1000, HiSeq2000, HiSeq2500_v125, HiSeq2500_v150, HiSeqX, NovaSeq6000 and Custom\n";
    }
    else if (*paramName == "custom_r1_quality_profile"){
        std::cerr<<" Specify the path to the file containing read 1 quality profile. \n"
        <<" This is a required parameter when the custom sequencer is chosen. \n";
    }
    else if (*paramName == "custom_r2_quality_profile"){
        std::cerr<<" Specify the path to the file containing read 2 quality profile. \n"
        <<" When paired-end sequencing is needed with a custom sequencer, both read 1 and read 2 quality profiles MUST also be specified. \n";
    }
    else if (*paramName == "single_or_bulk_sequencing"){
        std::cerr<<" Specify whether you want to perform single-cell or bulk-cell whole-genome sequencing. \n"
        <<" This parameter can take only values 'single' and 'bulk' for two different sequencing types. \n";
    }
    else if (*paramName == "number_of_cells_in_sample"){
        std::cerr<<" Specify the total number of cells you assume to have in your sample. \n"
        <<" Cells to sequence will be randomly sampled from a pool of these many cells. \n";
    }
    else if (*paramName == "number_of_cells_to_sequence"){
        std::cerr<<" Specify the total number of cells (damaged + undamaged) you want to sequence. \n"
        <<" These many cells will be randomly sampled from the total number of cells in the sample. \n"
        <<" This value is expected to be less than or equal to the total number of cells in the sample \n";
    }
    else if (*paramName == "total_read_coverage"){
        std::cerr<<" Specify the total read coverage you want to get from this sequencing (Double value expected). \n"
        <<" If single-cell sequencing, the coverage gets distributed over the number of cells to be sequenced. \n"
        <<" i.e, if 100 cells sequenced with a coverage of 100x each cell will have 1x coverage in single-cell sequencing \n";
    }
    else if (*paramName == "coverage_distribution"){
        std::cerr<<" Specify whether you want to use the read coverage distribution of MDA or not for single-cell sequencing. \n"
        <<" This parameter can take only values 'uniform' and 'mda' for two different coverage distribution types. \n"
        <<" This option to choose the WGA distribution is only available for single-cell sequencing \n";
    }
    else if (*paramName == "degree_of_GC_bias"){
        std::cerr<<" Specify the slope of the lines that make a triangular function for GC bias model. \n"
        <<" A double value is expected. And the same slope will be used for the +ve and -ve lines. \n";
    }
    else if (*paramName =="bin_size_for_GC_bias_estimation"){
        std::cerr<<" Specify a non-zero integer value for the bin size. GC bias will be estimated over these bins.\n"
        <<" Note that the smaller the bin size, the longer the simulation will take to run\n";
    }
    else if (*paramName == "do_paired_end_sequencing"){
        std::cerr<<" This parameter should be set \"True\" or \"False\" "
        <<"to specify whether or not you wish to perform paired-end sequencing \n";
    }
    else if (*paramName == "fragment_size_distribution_path"){
        std::cerr<<" Specify the path to the file containing the DNA fragment size distribution\n"
        <<" Each row in this file is expected to be space-seperated value pairs corresponding to the DNA fragment size and the normalized count of that fragment respectively\n"
        <<" Alternatively, the DNA fragment size distribution can be described using a beta function parameters. However, if fragment_size_distribution_path is set, \n"
        <<" then the beta function will be overriden with the provided fragment size distribution.\n";
    }
    else if (*paramName == "DNA_fragment_length"){
        std::cerr<<" Specify the minimum and maximum lengths of DNA fragments (in bp) obtained after size selection. This is different from the read length. \n"
        <<" Make sure the minimum and maximum values correspond to the lower and upper limit of the desired distribution respectively\n"
        <<" Alternatively, a file containing fragment size distribution can be provided using the parameter \'fragment_size_distribution_path\' \n";
    }
    else if (*paramName == "mode_DNA_fragment_length"){
        std::cerr<<" Specify the mode DNA fragment size for the desired DNA fragment size distribution. \n"
        <<" This value should be between the minimum and maximum DNA fragment sizes \n";
    }
    else if (*paramName == "beta_of_beta_distribution"){
        std::cerr<<" The beta parameter for the beta distribution needs to be greater than 1 \n";
    }
    else if (*paramName == "max_fraction_unknown_bases_in_reads"){
        std::cerr<<" Specify the allowable fraction of bases in a read to be unknown (N's). \n"
        <<" This value should be a double in the range [0,1] \n";
    }
    else if (*paramName == "fraction_of_other_oriented_read_pairs"){
        std::cerr<<" Specify what fraction of the total read pairs needs to be not in inward-orientation in paired-end sequencing. \n"
        <<" This value should be a double in the range [0,1]\n";
    }
    else if (*paramName == "read_artifacts_rate"){
        std::cerr<<" Specify the read artifacts formation rate for both read 1 and 2 combined. \n"
        <<" This value should be a double in the range [0,1]\n";
    }
    else if (*paramName == "make_summary_report"){
        std::cerr<<" This parameter should be set \"True\" or \"False\" "
        <<"to specify whether or not you wish to generate a summary report at the end of the run \n";
    }
    else if (*paramName == "structural_variation_frequency"){
         std::cerr<<" Set the mean number of structural-variant events per mutated cell. "
        <<"Use 0.0 to disable structural variants. \n";
    }
    else if (*paramName == "indel_frequency"){
         std::cerr<<" Set the mean number of short-indel events per mutated cell. "
        <<"This is independent of structural_variation_frequency. \n";
    }
    else if (*paramName == "proportion_delins"){
         std::cerr<<" Set the fraction of structural variants generated as Del-Ins. "
        <<"All four structural-variant proportions must sum to no more than 1. \n";
    }
    else if (*paramName == "min_delins_length" || *paramName == "max_delins_length"){
         std::cerr<<" Set the Del-Ins moved-segment length bounds in base pairs. \n";
    }
}
//--------------------------------------------------------------------------------------------



//--------------------------------------------------------------------------------------------
// This function will check the appropriateness of the parameters provided. 
// If there are critical mistakes, then exit with error.
//--------------------------------------------------------------------------------------------
void NGSParameters::resolve_protocol() {
    if (mode.induce_requested.has_value()) {
        if (main_keys.count("induce_seq") && induce_config.enabled != *mode.induce_requested)
            throw std::invalid_argument("Conflicting sequencing_protocol and legacy induce_seq");
        induce_config.enabled = *mode.induce_requested;
    }
}

// Resolve explicit and inferred choices before loading large inputs. A legacy
// SDD can contain just the layout, so exposure-dependent checks come later.
void NGSParameters::resolve_models() {
    const bool has_sdd = !sddfile_path.empty();
    const bool generation = structural_variation_frequency > 0 || indel_frequency > 0;
    const bool replay = !input_mutations_path.empty();
    mode.mutagen = mode.mutagen_requested.value_or(generation || replay);
    if (!mode.mutagen &&
        (generation || replay || (mode.mutagen_requested.has_value() && number_of_cells_to_mutate > 0)))
        throw std::invalid_argument("enable_mutagen=False conflicts with active mutation parameters; "
                                    "clear frequencies, replay path and mutated cell count");
    if (mode.mutagen && (!generation && !replay))
        throw std::invalid_argument(
            "enable_mutagen=True requires positive mutation frequency or input_mutations_path");
    if (mode.mutagen &&
        (number_of_cells_to_mutate < 1 || number_of_cells_to_mutate > num_of_cells_in_sample))
        throw std::invalid_argument(
            "MutaGen requires number_of_cells_to_mutate between 1 and number_of_cells_in_sample");
    if (mode.mutagen && replay && number_of_cells_to_mutate != 1)
        throw std::invalid_argument(
            "Mutation JSON replay requires number_of_cells_to_mutate = 1 (one saved cell per JSON)");
    if (induce_config.enabled && number_of_cells_to_mutate > 0)
        throw std::invalid_argument(
            "INDUCE-seq cannot be combined with a nonzero number_of_cells_to_mutate");
    if (mode.explicit_config && replay && generation)
        throw std::invalid_argument(
            "Explicit mutation replay requires zero mutation-generation frequencies");
    if (!mode.mutagen)
        number_of_cells_to_mutate = 0;
    mode.sdd_damage = mode.sdd_requested.value_or(has_sdd);
    if (mode.sdd_requested.has_value() && !*mode.sdd_requested && has_sdd)
        throw std::invalid_argument(
            "enable_sdd_damage=False requires no sddFilePath; provide genome_ploidy instead");
    if (mode.sdd_damage && !has_sdd)
        throw std::invalid_argument("SDD damage requires sddFilePath");
    if (!has_sdd && (is_merge_damages || is_adjust_dose))
        throw std::invalid_argument("SDD merge/dose adjustment requires sddFilePath");
    if (has_sdd && mode.layout_options)
        throw std::invalid_argument("Genome layout is taken from SDD; remove genome_ploidy, "
                                    "chromosome_order and unpaired_chromosomes");
    if (!has_sdd && mode.ploidy.empty())
        throw std::invalid_argument("No SDD file paths: specify genome_ploidy for an SDD-free WGS run");
    if (!has_sdd && mode.ploidy == "haploid" &&
        (mode.unpaired_chromosomes != 0 || mode.chromosome_order != "paired"))
        throw std::invalid_argument(
            "Haploid layout requires unpaired_chromosomes=0 and chromosome_order=paired (default)");
    if (induce_config.enabled && (!mode.sdd_damage || mode.mutagen))
        throw std::invalid_argument(
            "INDUCE-seq requires SDD damage and cannot be combined with MutaGen");
    if (mode.sdd_requested.value_or(false) && mode.mutagen)
        throw std::invalid_argument("Combined SDD damage and MutaGen is not supported");
    if (!induce_config.enabled && !induce_config.generate_reads)
        throw std::invalid_argument("generate_reads=False is supported only in INDUCE-seq mode");
}

// Only a populated SDD activates damage. A zero-exposure legacy file
// can supply chromosome order for a control or mutation run.
void NGSParameters::finalize_simulation_mode(int exposures, int chromosomes, int mapping,
                                             bool from_sdd) {
    if (from_sdd && exposures == 0 && mode.sdd_requested.value_or(false))
        throw std::invalid_argument("enable_sdd_damage=True requires at least one SDD exposure");
    mode.sdd_damage = from_sdd && exposures > 0;
    if (induce_config.enabled && !mode.sdd_damage)
        throw std::invalid_argument("INDUCE-seq requires at least one SDD exposure");
    if (mode.sdd_damage && mode.mutagen)
        throw std::invalid_argument("Combined SDD damage and MutaGen is not supported; use a "
                                    "zero-exposure SDD or standalone MutaGen");
    if (mode.mutagen && number_chromo != 0 && number_chromo != chromosomes)
        throw std::invalid_argument("number_chromo does not match resolved genome chromosome count");
    if (!from_sdd && number_chromo != 0 && number_chromo != chromosomes)
        throw std::invalid_argument(
            "number_chromo does not match FASTA-derived genome chromosome count");
    number_chromo = chromosomes;
    mode.chromosome_count = chromosomes;
    mode.mapping = mapping;
    mode.layout_source = from_sdd ? "SDD" : "FASTA";
}

std::string NGSParameters::resolved_mode_summary() const {
    const auto flag = [](bool x) {
        return x ? "true" : "false";
    };
    return std::string("Sequencing protocol: ") + (induce_config.enabled ? "INDUCE-seq" : "WGS") +
           "\nSDD damage enabled: " + flag(mode.sdd_damage) +
           "\nMutaGen enabled: " + flag(mode.mutagen) + "\nMutaGen action: " +
           (!mode.mutagen                  ? "disabled"
            : input_mutations_path.empty() ? "generation"
                                           : "replay") +
           "\nGenerate reads: " + flag(!induce_config.enabled || induce_config.generate_reads) +
           "\nMode selection: " + (mode.explicit_config ? "explicit/inferred" : "legacy/inferred") +
           "\nGenome layout source: " + mode.layout_source +
           "\nChromosome copies: " + std::to_string(mode.chromosome_count) + "\nChromosome mapping: " +
           (mode.mapping == 0   ? "haploid"
            : mode.mapping == 1 ? "diploid paired"
                                : "diploid grouped") +
           (mode.layout_source == "FASTA"
                ? "\nUnpaired chromosome records: " + std::to_string(mode.unpaired_chromosomes)
                : "") +
           "\n";
}

void NGSParameters::success_parameter(){
    //------------- Check if the provided parameter values are appropriate -----------------//
    std::string temp_str;                                                                       // A temporary strin object to hold parameter name

    // If user wants to merge damages from multiple particles: 
    if(get_merge_damages_from_particles()){
        size_t reqSize = static_cast<size_t>(get_num_of_particles_to_merge());                  // Get the number of particles to merge
        //check if an appropriate number of SDD files are provided
        if (reqSize != (get_sddfile_path()).size()){                                            // Exit with an error if number of SDD paths given not matches with reqired number
            std::cerr<<"\n ERROR: Mismatch between the number of particles to merge("<<reqSize<<") and the number of SDD files provided("<<(get_sddfile_path()).size()<<")"<<'\n';
            temp_str= "number_of_particles_to_merge"; help_parameter(&temp_str);                // Print help for number of particles to merge parameter
            temp_str= "sddFilePath"; help_parameter(&temp_str);                                 // Print help for SDD file path parameter
            exit(EXIT_FAILURE);
        }
    }else{
        //If there are more than one SDD file path given, but the merge damage flag is off:
        if ((get_sddfile_path()).size()>1){
            std::cerr<<"\n ERROR: More than one SDD file paths are provided\n"
            <<" If you wish to merge damages from multiple SDD files, specify using \'merge_damages_from_multiple_particles parameter\'\n";
            exit(EXIT_FAILURE);
        }
    }

    // Validate each SDD path when the run supplies an SDD.
    for (auto element : get_sddfile_path()){                                                    // Iterate through each element of the vector sddfile_path
        if (!checkFileExists(&element)){
            std::cerr<<"\n ERROR: Unable to read the SDD file : "<< element<<'\n';
            temp_str= "sddFilePath"; help_parameter(&temp_str);
            exit(EXIT_FAILURE);
        }else{
            std::cout<<"\n Successfully read the SDD file : "<< element<<'\n';
        }
    }

    // If user wants to adjust the damages according to the actual dose delivered in each exposure
    if(get_adjust_damages_with_actual_dose()){
        size_t reqSize = (get_sddfile_path()).size();                                           // Get the number of SDD files provided
        //check if an appropriate number of actual dose delivered files are provided
        if (reqSize != (*get_actual_dosefile_path()).size()){                                   // Exit with an error if number actual dose delivered files paths given not matches with reqired number
            std::cerr<<"\n ERROR: Mismatch between the number of particles to merge("<<reqSize<<") and the number of actual dose delivered files provided("<<(*get_actual_dosefile_path()).size()<<")"<<'\n';
            temp_str= "actual_dose_delivered_data"; help_parameter(&temp_str);                  // Print help for actual_dose_delivered_data parameter
            exit(EXIT_FAILURE);
        }
        // User MUST provide a valid path(s) to Actual_dose_delivered file(s). If not, exit with error
         for (auto element : *(get_actual_dosefile_path())){                                    // Iterate through each element of the vector actual_dosefile_path
            if (!checkFileExists(&element)){
                std::cerr<<"\n ERROR: Unable to read the Actual_dose_delivered file : "<< element<<'\n';
                temp_str= "actual_dose_delivered_data"; help_parameter(&temp_str);
                exit(EXIT_FAILURE);
            }else{
                std::cout<<"\n Successfully read the Actual_dose_delivered file : "<< element<<'\n';
            }
        }
    }

    // If the reference genome is user specified, then the filename should be valid. Else, exit with error
    const bool need_reference=!induce_config.enabled || (induce_config.generate_reads &&
        (induce_config.cache_path.empty() || !std::filesystem::is_regular_file(induce_config.cache_path)));
    if (need_reference && !checkFileExists(get_reference_genome())){
        std::cerr<<"\n ERROR: Unable to read the reference genome file provided : "<< *get_reference_genome()<<'\n';
        temp_str= "reference_genome_FASTAfile"; help_parameter(&temp_str);
        exit(EXIT_FAILURE);
    }else if(need_reference){
        std::cout<<"\n Successfully read the reference genome file : "<< *get_reference_genome()<<'\n';
    }
    
    
    if(induce_config.enabled) {
        if(!checkFileExists(&induce_config.fragment_path)||!checkFileExists(&induce_config.probability_path))
            throw std::runtime_error("Missing INDUCE-seq fragment or retention distribution");
        if(get_num_of_cells_to_sequence()>get_num_of_cells_in_sample() || get_num_of_cells_to_sequence()<1)
            throw std::runtime_error("Invalid INDUCE-seq cell counts");
        if(!induce_config.generate_reads) return;
    }
    // Check if the user specified Illumina sequencer profile is in the list of built-in sequencer profiles
    auto it = std::find_if(list_sequencers.begin(),list_sequencers.end(), [this](const std::string& s){return compareStrings(&s, get_sequencer());});
    std::vector<int>::size_type index;
    if ( it == list_sequencers.end()){
        std::cerr<<"\n ERROR: Illumina sequencer name provided : "<< *get_sequencer()<<" is not compatible \n";
        temp_str = "illumina_sequencer"; help_parameter(&temp_str);
        exit(EXIT_FAILURE);
    }else{
        std::cout<<"\n Successfully set the Illumina sequencer : "<< *get_sequencer()<<'\n';
        index = std::distance(list_sequencers.begin(), it);                                     // Calculate the index of the sequencer name in the list
    }

    // Check if the user provided read length is appropriate
    if (index < list_read_lengths.size()){                                                      // If a built-in sequencer is chosen
        // Zero requests the built-in maximum and is the normal default.
        const int maximum = list_read_lengths[index];
        if (get_read_length() > maximum)
            std::cerr << "WARNING: " << *get_sequencer() << " supports up to " << maximum
                      << " bp. Using that length instead of " << get_read_length() << " bp.\n";
        if (get_read_length() == 0 || get_read_length() > maximum)
            set_read_length(maximum);
        set_read_quality_profiles(index);                                                       // Set the filenames of read quality profiles accordingly
    }else{                                                                                      // If the custom sequencer is selected
        std::string empty_path = "\"\"";                                                        // Temporary string to hold empty path, which is the default value
        if(get_paired_end_sequencing() && *get_custom_r2_quality_profile_path()== empty_path){  // If paired-end sequencing is needed, read 2 quality profile must also be provided 
            std::cerr<<"\n ERROR: The path to the read 2 quality profile MUST be provided with the custom sequencer \n";
            temp_str = "custom_r2_quality_profile"; help_parameter(&temp_str);
            exit(EXIT_FAILURE);
        }
        if(*get_custom_r1_quality_profile_path() == empty_path){                                // User must provide the read 1 quality profile for the custom sequencer
            std::cerr<<"\n ERROR: The path to the read 1 quality profile MUST be provided with the custom sequencer \n";
            temp_str = "custom_r1_quality_profile"; help_parameter(&temp_str);
            exit(EXIT_FAILURE);
        }
        set_custom_read_quality_profiles();
        if(get_read_length() == 0){
            std::cerr<<"\n ERROR: A non-zero read length must be provided with the custom sequencer \n";
            exit(EXIT_FAILURE);
        }
    }

    // Check if the number of cells to sequence is > number of cells in the sample. If true, exit with error
    if (get_num_of_cells_to_sequence() > get_num_of_cells_in_sample()){
        std::cerr<<"\n ERROR: The number of cells you wish to sequence ("<<get_num_of_cells_to_sequence()<<") is more than the total number of cells in the sample ("<<get_num_of_cells_in_sample()<<")\n";
        temp_str= "number_of_cells_to_sequence"; help_parameter(&temp_str);
        exit(EXIT_FAILURE);
    }

    // Check if MDA read coverage is set for bulk-cell sequencing and not single-cell sequencing
    if (*get_coverage_distribution()=="mda"){
        if(*get_sequencing_mode()=="bulk"){
            std::cerr<<"\n WARNING: MDA distribution is not available for bulk-cell sequencing\n"
            <<"  ----- Re-setting \"coverage_ditribution\" to \'Uniform\' ----- \n";
            std::string paramValue = "uniform"; std::string paramName = "coverage_distribution"; 
            set_coverage_distribution(&paramName, &paramValue);
        }
    }

    // Check if the bin size provided for calculating GC bias is zero. 
    if (get_degree_of_GC_bias()!=0.0){
        if(get_GC_binSize() <= 0){
            temp_str="bin_size_for_GC_bias_estimation"; help_parameter(&temp_str);
            exit(EXIT_FAILURE);
        }
    }


    // If user wants to do paired-end sequencing, make sure the bounds of the DNA fragment length distributions are appropriate. Else exit with error
    if (get_paired_end_sequencing()){
        std::string empty_path = "\"\"";                                                        // Temporary string to hold empty path, which is the default value
        if(*get_fragment_size_distribution_path()!=empty_path){                                 // If the fragment size distribution from a file should be used, then check the file
            if (!checkFileExists(get_fragment_size_distribution_path())){
                std::cerr<<"\n ERROR: Unable to read the fragment size distribution file provided : "<< *get_fragment_size_distribution_path()<<'\n';
                temp_str= "fragment_size_distribution_path"; help_parameter(&temp_str);
                exit(EXIT_FAILURE);
            }else{
                std::cout<<"\n Successfully read the fragment size distribution file : "<< *get_fragment_size_distribution_path()<<'\n';
                set_is_fragment_distribution_from_file();
            }
        }else{                                                                                 // If the beta function should be used to generate the distribution, then check the beta parameters. 
            if (get_min_DNA_fragment_length()>=get_max_DNA_fragment_length()){
                std::cerr<<"\n ERROR: The maximum DNA fragment length ("<<get_max_DNA_fragment_length()<<" bp) provided is equal/smaller than the minimum DNA fragment length ("<<get_min_DNA_fragment_length()<<" bp)\n";
                temp_str= "DNA_fragment_length"; help_parameter(&temp_str);
                exit(EXIT_FAILURE);
            }
            if (get_min_DNA_fragment_length()>=get_mode_DNA_fragment_length() || get_max_DNA_fragment_length()<=get_mode_DNA_fragment_length()){
                std::cerr<<"\n ERROR: The mode DNA fragment length ("<<get_max_DNA_fragment_length()<<") provided is not between the lower and upper bounds given ( ["<<get_min_DNA_fragment_length()<<","<<get_max_DNA_fragment_length()<<"] )\n";
                temp_str= "mode_DNA_fragment_length"; help_parameter(&temp_str);
                exit(EXIT_FAILURE);
            }
        }
    }


}
//--------------------------------------------------------------------------------------------