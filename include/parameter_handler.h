#ifndef PARAMETER_HANDLER_H
#define PARAMETER_HANDLER_H

#include <iostream>
#include <string>
#include <vector>
#include <cstddef>
#include <set>
#include <optional>
#include <map>
#include <utility>

struct SequencingPipelineConfig {
    std::size_t fragments_per_job = 4096, segment_queue_capacity = 2;
    std::size_t segment_memory_budget_mib = 512;
    std::size_t work_queue_capacity = 0, output_queue_capacity = 0, max_inflight_blocks = 0;
    int gzip_compression_level = 3, max_attempts_per_fragment = 10000;
    bool preserve_block_order = true;
    bool mutation_edit_maps = true;
    bool sdd_edit_maps = true;
    int total_thread_budget = 0; // 0 preserves legacy ART worker count

    double maximum_fraction_failed_fragments = 0.0;
};

struct InduceSeqConfig {
    bool enabled = false, generate_reads = true, compress_output = true, output_dsbs = false,
         output_sequenced_dsbs = false, remove_strands_with_ssbs = true;
    int dsb_threshold = 10, p5_length = 58;
    double max_overlap = .3, keep_probability = .2;
    std::string p7_adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACIIIIIIATCTCGTATGCCGTCTTCTGCTTG";
    std::string fragment_path, probability_path, cache_path, parameter_path;
};

struct SimulationMode {
    std::optional<bool> sdd_requested, mutagen_requested, induce_requested;
    std::string ploidy; // required for FASTA-derived layouts
    std::string chromosome_order = "paired";
    int unpaired_chromosomes = 0;
    bool sdd_damage = false, mutagen = false, explicit_config = false;
    bool layout_options = false;
    std::string layout_source;
    int chromosome_count = 0, mapping = 0;
};

class NGSParameters {
    SimulationMode mode;
    bool strict_reference_identity = false, exact_sdd_lengths = false;
    unsigned requested_seed = 0;
    std::map<std::string, std::string> assigned_parameters;
    std::string reference_identity_json, final_output_directory;
    void resolve_protocol();
    void resolve_models();
    InduceSeqConfig induce_config;
    enum class ParamSource { normal, main_user, induce_default, induce_user };
    ParamSource source = ParamSource::normal;
    std::set<std::string> main_keys;
    SequencingPipelineConfig pipeline_config;

public:
    unsigned get_requested_seed() const { return requested_seed; }

    const auto& get_assigned_parameters() const { return assigned_parameters; }

    bool require_reference_identity() const { return strict_reference_identity; }

    bool exact_reference_lengths() const { return exact_sdd_lengths; }

    void set_reference_identity(std::string identity) { reference_identity_json = std::move(identity); }

    const std::string& get_reference_identity() const { return reference_identity_json; }

    void set_staged_output(const std::string& stage, const std::string& final_path) {
        output_directory = stage;
        final_output_directory = final_path;
    }

    const std::string& get_final_output_directory() const {
        return final_output_directory.empty() ? output_directory : final_output_directory;
    }

    const SimulationMode& get_simulation_mode() const { return mode; }

    void finalize_simulation_mode(int exposures, int chromosomes, int mapping, bool from_sdd);
    std::string resolved_mode_summary() const;

    const InduceSeqConfig& get_induce_config() const { return induce_config; }

    const SequencingPipelineConfig& get_pipeline_config() const { return pipeline_config; }

    int get_phase_thread_budget() {
        return pipeline_config.total_thread_budget ? pipeline_config.total_thread_budget
                                                   : get_number_of_threads();
    }

private:
    std::string default_parameter_file;                                          // Object holding defualt parameter file path w.r.t the dataFolderPath
    std::string default_parameter_file_name;                                     // Object holding defualt parameter file name. Hard-coded value
    std::string dataFolderPath;                                                  // Variable to hold the path to the folder containing all the required data files
    // Following variable objects hold respective parameter value(s)
    unsigned int random_seed;                                                    // RNG seed value. If user provides, fixed value will be stored, else random
    int number_of_threads;                                                       // Number of threads that user requested. Default is 1
    bool is_merge_damages{false};                                                // Assigns 1 if parameter value is "True" or "true". Else 0. If damages from different SDD to be merged
    int num_particles_to_merge;                                                  // Intiger value indicating the number of particle-simulations to merge
    std::vector<std::string> names_of_particles_to_merge;                        // Vector to hold the list of particles for which 'is_merge_damages' applicable
    std::vector<std::string> sddfile_path;                                       // Vector to hold the paths to SDD files from different particles to construct a genome
    bool is_adjust_dose{false};                                                  // If damages needs to be adjusted with actual dose delivered
    std::vector<std::string> actual_dosefile_path;                               // Vector to hold the paths to files containing actual dose deposited in each run by each particle
    std::string reference_genome_file_name;                                      // Variable holding reference genome fasta file name
    std::string reference_genome_file;                                           // Variable holding reference genome fasta file path
    double max_diff_model_Vs_reference;                                          // Variable to hold the maximum acceptable difference in the lengths of MC model genome and the reference genome in percentage
    std::string output_directory;                                                // Path to the output directory where all the fastq files generated should be stored
    //int dsb_threshold;                                                           // This will hold the threshold distance between two opposite SSBs to form a DSB, in bp.
    std::string sequencer;                                                       // Name of the illumina sequencer to be used. Must be one with the build-in error profiles
    std::vector<std::string> list_sequencers;                                    // The list of names of all the built-in sequencer profiles we have
    int read_length;                                                             // Automatically set the read length based on the user provided sequencer name.
    std::vector<int> list_read_lengths;                                          // The list of read lengths of all the built-in sequencers in order of their names
    std::string r1_quality_profile;                                              // File name of the read 1 quality profile of the sequencer user-selected 
    std::string path_to_custom_r1_quality_profile;                               // This variable will hold user provided (custom) read 1 quality profile file path
    std::vector<std::string> list_r1_quality_profiles;                           // The list of file names of read 1 quality profiles of all the built-in sequencers in order of their names
    std::string r2_quality_profile;                                              // File name of the read 2 quality profile of the sequencer user-selected 
    std::string path_to_custom_r2_quality_profile;                               // This variable will hold user provided (custom) read 2 quality profile file path
    std::vector<std::string> list_r2_quality_profiles;                           // The list of file names of read 2 quality profiles of all the built-in sequencers in order of their names
    std::string sequencing_mode;                                                 // This value sets if user wants single-cell or bulk-cell sequencing
    int num_of_cells_in_sample;                                                  // Total number of cells we assume to have in a sample. Cells to sequence will be randomly sampled from this sample
    int num_of_cells_to_sequence;                                                // Total number of cells to be sequenced (damaged or not) at the end of a single run of this program
    double total_read_coverage;                                                  // Total read coverage: collectively from all cells sequenced
    std::string coverage_distribution;                                           // Read coverage distribution to be generated based on the WGA technique used
    double degree_of_GC_bias;                                                    // Slope of the triangular function that is used for GC bias model
    int GC_binSize;                                                              // Bin size to be used for GC bias calculations
    bool is_paired_end_seq{false};                                               // True if user wishes to have paired-end sequencing
    std::string fragment_size_distribution_path;                                 // Path to the file storing the DNA fragment size distribution data
    bool is_fragment_size_distribution{false};                                   // Flag to indicate if the file with fragment size distribution was provided or not
    int min_DNA_fragment_length;                                                 // Minimum size of the DNA fragment in bp to be generated for paired-end sequencing
    int max_DNA_fragment_length;                                                 // Maximum size of the DNA fragment in bp to be generated for paired-end sequencing
    double mode_DNA_fragment_length;                                             // Mode value of the DNA fragment size distribution we want to generate
    double beta_of_beta_distribution;                                            // Beta value of the PDF that we want to use for the beta distribution that will represent the DNA fragment distribution
    int max_errors_in_read;                                                      // Maximum number of indel errors that can be in a read
    double max_fraction_unknown_bases_in_reads;                                  // User-specified fraction of maximum allowed unknown bases in a read
    int N_threshold_in_reads;                                                    // Maximum number of unknown bases (N's) allowed in a read calculated from max_fraction_unknown_bases_in_reads
    double fraction_nonFR_read_pairs;                                            // User-specified fraction of non-inward oriented (RF, FF, RR) read pairs in pair-end sequencing
    double read_artifacts_rate;                                                  // Rate of read artifacts formation for read 1 and 2 combined
    double r1_insError_rate;                                                     // Insertion error rate in read 1 
    double r1_delError_rate;                                                     // Deletion error rate in read 1 
    double r2_insError_rate;                                                     // Insertion error rate in read 2 
    double r2_delError_rate;                                                     // Deletion error rate in read 2 
    std::string fastq_filename_prefix;                                           // String to hold the user-specified fastq output filename prefix
    bool is_summary_report{false};                                               // True if user wishes to generate a summary report at the end of the run
    double structural_variation_frequency{0.0};                                       // Mean number of structural-variant events generated per mutated cell
    double indel_frequency{0.0};                                                  // Independent mean number of short-indel events generated per mutated cell
    double proportion_long_deletions{0.0};
    double proportion_balanced_inversions{0.0};
    double proportion_balanced_translocations{0.0};
    double proportion_delins{0.0};                                               // Fraction of structural variants generated as deletion-insertion composites
    int min_long_deletion_length{1000};
    int max_long_deletion_length{10000};
    int min_balanced_inversion_length{50};
    int max_balanced_inversion_length{10000};
    int min_balanced_translocation_length{5000};
    int max_balanced_translocation_length{100000};
    int min_delins_length{100};
    int max_delins_length{1000};
    int min_indel_length{1};
    int max_indel_length{99};
    int number_of_cells_to_mutate{0};
    int number_chromo{0};
    std::string input_mutations_path;

public:
    NGSParameters();                                                             // Default constructor
    void process_parameterFile(const std::string*, NGSParameters&, std::string*);// Function to set all the user-defined sequencing parameters
    void set_parameters(std::string*, std::string*);                             // Mother function, when called will initiate all set functions

    void set_random_seed(std::string*);                                          // function to set the RNG seed if there is one provided
    unsigned int get_random_seed();                                              // function to get the random seed

    void set_number_of_threads(std::string*);                                    // function to set the number of threads user requested
    int get_number_of_threads();                                                 // function to get the number of threads user requested

    void set_merge_damages_from_particles(std::string*, std::string*);           // function to set 'is_merge_damages' 
    bool get_merge_damages_from_particles();                                     // function to get 'is_merge_damages' 

    void set_num_of_particles_to_merge(std::string*);                            // function to set 'num_particles_to_merge'
    int get_num_of_particles_to_merge();                                         // function to get 'num_particles_to_merge'

    void set_names_of_particles_to_merge(std::string*);                          // function to set 'names_of_particles_to_merge' 
    const std::vector<std::string>* get_names_of_particles_to_merge();           // function to get 'names_of_particles_to_merge'

    void set_sddfile_path(std::string*);                                         // function to set 'sddfile_path'
    std::vector<std::string>& get_sddfile_path();                                // function to get 'sddfile_path'

    void set_adjust_damages_with_actual_dose(std::string*, std::string*);        // function to set 'adjust_damages_with_actual_dose'
    bool get_adjust_damages_with_actual_dose();                                  // function to get 'adjust_damages_with_actual_dose'

    void set_actual_dosefile_path(std::string*);                                 // function to set 'actual_dosefile_path'
    const std::vector<std::string>* get_actual_dosefile_path();                  // function to get 'actual_dosefile_path'

    void set_reference_genome(std::string*, std::string*);                       // function to set the reference genome path
    const std::string* get_reference_genome();                                   // function to get the reference genome path

    void set_max_acceptable_seq_length_difference(std::string*);                 // function to set the 'max_diff_model_Vs_reference' value
    double get_max_acceptable_seq_length_difference();                           // function to get the 'max_diff_model_Vs_reference' value

    void set_output_directory(std::string*);                                     // function to set the path to output directory
    const std::string* get_output_directory();                                   // function to get the output directory path

    //void set_dsb_threshold(std::string*);                                        // function to set the DSB threshold value
    //int get_dsb_threshold();                                                     // function to get the DSB threshold values

    void set_input_mutations_path(std::string*);
    const std::string* get_input_mutations_path();

    void set_sequencer(std::string*);                                            // function to set the name of the illumina sequencer
    const std::string* get_sequencer();                                          // function to get the sequencer name

    void set_read_length(std::string*);                                          // function to set the read length 
    void set_read_length(int);                                                   // overloading the function to take an int argument
    int get_read_length();                                                       // function to get the read length 

    void set_read_quality_profiles(int);                                         // function to set the bult-in read quality profile according to the sequencer
    const std::string* get_r1_quality_profile();
    const std::string* get_r2_quality_profile();

    void set_custom_r1_quality_profile_path(std::string*);                       // function to set the 'path_to_custom_r1_quality_profile'
    const std::string* get_custom_r1_quality_profile_path();                     // function to get the 'path_to_custom_r2_quality_profile'
    void set_custom_r2_quality_profile_path(std::string*);                       // function to set the 'path_to_custom_r1_quality_profile'
    const std::string* get_custom_r2_quality_profile_path();                     // function to get the 'path_to_custom_r2_quality_profile'

    void set_custom_read_quality_profiles();                                     // function to set the user-provided read quality profile for custom sequencer

    void set_sequencing_mode(std::string*, std::string*);                        // function to set the sequencing mode: single-cell or bulk-cell
    const std::string* get_sequencing_mode();                                    // function to get the sequencing mode

    void set_num_of_cells_in_sample(std::string*, std::string*);                 // function to set the 'num_of_cells_in_sample'
    int get_num_of_cells_in_sample();                                            // function to get the 'num_of_cells_in_sample'

    void set_num_of_cells_to_sequence(std::string*, std::string*);               // function to set the 'num_of_cells_to_sequence'
    int get_num_of_cells_to_sequence();                                          // function to get the 'num_of_cells_to_sequence'

    void set_total_read_coverage(std::string*, std::string*);                    // function to set the read coverage value
    double get_total_read_coverage();                                            // function to get the total read coverage

    void set_coverage_distribution(std::string*, std::string*);                  // function to set the read coverage distribution
    const std::string* get_coverage_distribution();                              // function to get the read coverage distribution
    
    void set_degree_of_GC_bias(std::string*, std::string*);                      // function to set the degree_of_GC_bias
    double get_degree_of_GC_bias();                                              // function to get the degree_of_GC_bias

    void set_GC_binSize(std::string*);                    
    int get_GC_binSize();

    void set_paired_end_sequencing(std::string*, std::string*);                  // function to set 'is_paired_end_seq'
    bool get_paired_end_sequencing();                                            // function to get 'is_paired_end_seq'

    void set_fragment_size_distribution_path(std::string*, std::string*);        // function to set 'fragment_size_distribution_path'
    const std::string* get_fragment_size_distribution_path();                    // function to get 'fragment_size_distribution_path'
    void set_is_fragment_distribution_from_file();                               // function to set 'is_fragment_size_distribution'
    bool get_is_fragment_distribution_from_file();                               // function to return 'is_fragment_size_distribution'

    void set_min_DNA_fragment_length(std::string*);                              // function to set the minimum DNA fragment length. Different from read length
    int get_min_DNA_fragment_length();                                           // function to get the minimum DNA fragment length
    
    void set_max_DNA_fragment_length(std::string*);                              // function to set the maximum DNA fragment length
    int get_max_DNA_fragment_length();                                           // function to get the maximum DNA fragment length
    
    void set_mode_DNA_fragment_length(std::string*);                             // function to set the mode value of the DNA fragment length distribution
    double get_mode_DNA_fragment_length();                                       // function to get the mode value of the DNA fragment length distribution
    
    void set_beta_of_beta_distribution(std::string*, std::string*);              // function to set the beta parameter of the beta distribution for the fragment size
    double get_beta_of_beta_distribution();                                      // function to get the beta parameter of the beta distribution for the fragment size

    void set_max_errors_in_read(std::string*);                                    // function to set the maximum number of errors in a read 
    int get_max_errors_in_read();                                                 // function to get the maximum number of errors in a read 
    
    void set_max_fraction_unknown_bases_in_reads(std::string*, std::string*);    // function to set the max_fraction_unknown_bases_in_reads
    double get_max_fraction_unknown_bases_in_reads();                            // function to get the max_fraction_unknown_bases_in_reads

    void set_N_threshold_in_reads(int, double);                                  // function to set the threshold of unknown bases in a read based on read length and max_fraction_unknown_bases_in_reads
    int get_N_threshold_in_reads();                                              // function to get the threshold of unknown bases in a read

    void set_fraction_nonFR_read_pairs(std::string*, std::string*);              // function to set fraction_nonFR_read_pairs
    double get_fraction_nonFR_read_pairs();                                      // function to get fraction_nonFR_read_pairs

    void set_read_artifacts_rate(std::string*, std::string*);
    double get_read_artifacts_rate();

    void set_insertion_error_rate_read1(std::string*);                           // function to set the insertion error rate in read 1 
    double get_insertion_error_rate_read1();                                     // function to get the insertion error rate in read 1 
    
    void set_deletion_error_rate_read1(std::string*);                            // function to set the deletion error rate in read 1 
    double get_deletion_error_rate_read1();                                      // function to get the deletion error rate in read 1 
    
    void set_insertion_error_rate_read2(std::string*);                           // function to set the insertion error rate in read 2 
    double get_insertion_error_rate_read2();                                     // function to get the insertion error rate in read 2
    
    void set_deletion_error_rate_read2(std::string*);                            // function to set the deletion error rate in read 2 
    double get_deletion_error_rate_read2();                                      // function to get the deletion error rate in read 2 

    void set_output_fastq_filename_prefix(std::string*);                         // function to set the fastq output filename prefix
    const std::string* get_output_fastq_filename_prefix();                       // function to get the fastq output filename prefix

    void set_summary_report(std::string*, std::string*);                         // function to set "is_summary_report"
    bool get_summary_report();                                                   // function to get "is_summary_report"

    void help_parameter(std::string*);                                           // Function to print help message for every parameter
    void success_parameter();                                                    // Function to check the appropriateness of all parameters

    void set_structural_variation_frequency(std::string*, std::string*);
    double get_structural_variation_frequency();

    void set_indel_frequency(std::string*, std::string*);
    double get_indel_frequency();

    void set_proportion_long_deletions(std::string*);
    double get_proportion_long_deletions();

    void set_proportion_balanced_inversions(std::string*);
    double get_proportion_balanced_inversions();

    void set_proportion_balanced_translocations(std::string*);
    double get_proportion_balanced_translocations();

    void set_proportion_delins(std::string*);
    double get_proportion_delins();

    void set_min_long_deletion_length(std::string*);
    int get_min_long_deletion_length();

    void set_min_balanced_inversion_length(std::string*);
    int get_min_balanced_inversion_length();

    void set_min_balanced_translocation_length(std::string*);
    int get_min_balanced_translocation_length();

    void set_min_delins_length(std::string*);
    int get_min_delins_length();

    void set_min_indel_length(std::string*);
    int get_min_indel_length();

    void set_max_long_deletion_length(std::string*);
    int get_max_long_deletion_length();

    void set_max_balanced_inversion_length(std::string*);
    int get_max_balanced_inversion_length();

    void set_max_balanced_translocation_length(std::string*);
    int get_max_balanced_translocation_length();

    void set_max_delins_length(std::string*);
    int get_max_delins_length();

    void set_max_indel_length(std::string*);
    int get_max_indel_length();

    void set_number_of_cells_to_mutate(std::string*);
    int get_number_of_cells_to_mutate();

    void set_number_chromo(std::string*);
    int get_number_chromo();
};

#endif