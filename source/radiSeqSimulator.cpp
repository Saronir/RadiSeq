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
#include <sstream>
#include <limits>
#include <filesystem>

#include "support_functions.h"
#include "fileio.h"
#include "parameter_handler.h"
#include "sddfile_handler.h"
#include "random_generator.h"
#include "fastafile_handler.h"
#include "mutationfile_handler.h"
#include "sequencing.h"
#include "summary_report.h"


int main(int argc, char* argv[]) try {
    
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
    radiseq::ThreadPool pool(radiseq::pool_workers(parameters.get_number_of_threads(),
                                                   parameters.get_pipeline_config().total_thread_budget));
    std::cout<<"Unified native worker pool: workers="<<pool.size()<<" coordinator=1\n";
    GCBias::set_GCbias_slope(parameters.get_degree_of_GC_bias());                                               // Set the GC Bias slope from parameters for later. Slope of zero for no bias.
    GCBias::set_GCbias_binSize(parameters.get_GC_binSize());                                                    // Set the GC fraction calculating bin size.

    //-------------- Stage 2: Reading all the SDD files -----------------//
    NGSsdd SDDdata;                                                                                             // Initializing SDDdata of the class NGSsdd
    std::cout<<"\n ----- Initiating SDD file processing ----- "<<std::endl;
    SDDdata.process_sddfile(SDDdata, parameters);                                                               // Process the data from all the SDD files provided

    std::cout<<"\n Found "<<SDDdata.get_num_of_exposures()<<" damaged cells in the SDD file(s)\n";
    std::string output_directory = *parameters.get_output_directory();                                          // Output directory path for all output files
    if(!checkFolderExists(output_directory.c_str())){                                                           // If output directory does not exist already
        mkdir(output_directory.c_str(), 0700);                                                                  // Create one; 0700:only owner will have read, write, and execute permissions on the created directory.
    }
    // Creating a temporary directory to store damaged cell genome FASTA files that will get generated
    std::string tempFolderPath = output_directory + "/temp";                                                    // Create a path for the temporary folder
    mkdir(tempFolderPath.c_str(), 0700);                                                                        // Create a temp directory for individual fasta files for damaged cells
    
    const bool replay = !parameters.get_input_mutations_path()->empty();
    if (replay && !check_mutation_file(*parameters.get_input_mutations_path()))
        throw std::runtime_error("Invalid input_mutations_path: "+*parameters.get_input_mutations_path());
    if (replay && parameters.get_number_of_cells_to_mutate()!=1)
        throw std::runtime_error("Mutation JSON replay requires number_of_cells_to_mutate = 1 (one saved cell per JSON)");
    const bool mutations_enabled = replay || parameters.get_structural_variation_frequency() > 0.0 || parameters.get_indel_frequency() > 0.0;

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
    long ref_seq_length = buildUndamagedGenomeTemplate_MM(genomeTemplate_data, templateSize, SDDdata.get_num_chrom(), SDDdata.get_chrom_mapping(), parameters.get_reference_genome(), ref_chrm_weights, &average_GC_content, parameters.get_GC_binSize());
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
    // Make sure the difference between the reference genome length and the MC model length is within the required limit
    double percent_diff_seq_length = ((std::abs(SDDdata.get_sdd_genome_length()-ref_seq_length))/ref_seq_length)*100;
    if(*parameters.get_sequencer() != "test"){                                                                  // For all scenarios other than the test run,
        if(percent_diff_seq_length>parameters.get_max_acceptable_seq_length_difference()){                      // If the reference seq length and the monte carlo model seq length are different more than the value specified
            std::cerr<<"\n ERROR: The reference sequence length ("<<ref_seq_length<<" bp) and "
                     <<"the Monte Carlo model genome length("<<SDDdata.get_sdd_genome_length()<<" bp) \n"
                     <<" are significantly different (>"<<parameters.get_max_acceptable_seq_length_difference() <<"%) \n";
            exit(EXIT_FAILURE);
        }else{
            if (SDDdata.get_sdd_genome_length()>ref_seq_length){                                                // If the reference sequence is smaller than the MC model's genome
                std::cerr<<"\n WARNING: Reference sequence length ("<<ref_seq_length<<" bp) is smaller "
                         <<"than the Monte Carlo model genome("<<SDDdata.get_sdd_genome_length()<<" bp). \n"
                         <<" So damages beyond the reference sequence length will be ignored from sequencing. \n";
            }else{                                                                                              // If the reference sequence is smaller than the MC model's genome
                std::cerr<<"\n WARNING: Reference sequence length ("<<ref_seq_length<<" bp) is bigger "
                         <<"than the Monte Carlo model genome("<<SDDdata.get_sdd_genome_length()<<" bp). \n"
                         <<" Expect inaccuracies beyond the Monte Carlo model genome length. \n";
            }
        }
    }
    std::cout<<"\n Successfully completed the SDD file processing "<<std::endl;

    /*  Before damage is  placed on any cells we might want to insert mutations semi-randomly into the population.

    */
    std::vector<std::string>& sdd_paths = parameters.get_sddfile_path();                          
    std::vector<std::vector<double>> line_weights_in_cell_files{static_cast<size_t>(SDDdata.get_num_of_exposures())};// Vector to store the vector that contains the weights of each line in the cell's fasta file. Weighted according to the segment length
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


    // Read each cell (exposure) damage data from the SDD file, adjust the damages according to the actual dose delivered if necessary,
    // then combine multiple radiation damages on the same cell if needed, find DSB locations and then build a damaged genome FASTA file for each cell   
    // But do all that, ONLY if the number of damaged data (exposure) is more than 0
    //std::vector<std::string>& sdd_paths = parameters.get_sddfile_path();                          
    //std::vector<std::vector<double>> line_weights_in_cell_files{static_cast<size_t>(SDDdata.get_num_of_exposures())};// Vector to store the vector that contains the weights of each line in the cell's fasta file. Weighted according to the segment length

    // Flat cell tasks: one run-wide pool, no nested teams or worker waits.
    const auto damaged=static_cast<std::size_t>(SDDdata.get_num_of_damagedCells_toBuild());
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
            for(std::size_t j=0;j<count;++j) batch.jobs.emplace_back(pool.submit([&,cell=first+j]{
                auto damage=SDDdata.read_exposure(sdd_paths,cell,adjust,seed);
                auto result=radiseq::build_sdd_edit_map(reference,damage);
                if(!sdd_maps) radiseq::write_genome_fasta(tempFolderPath+"/Damaged_cell_"+std::to_string(cell+1)+".fa",result.records);
                return result;
            }));
            // Publish in cell-index order; each task only reads shared reference.
            for(std::size_t j=0;j<count;++j) {
                auto result=batch.jobs[j].get();
                const auto cell=first+j;
                const auto name="Damaged_cell_"+std::to_string(cell+1)+".fa";
                std::size_t bases=0,pieces=0;
                for(const auto& record:result.records) {bases+=record.sequence.size();pieces+=record.sequence.piece_count();}
                std::cout<<"SDD edit map: "<<name<<" records="<<result.records.size()<<" pieces="<<pieces
                         <<" logical_bases="<<bases<<" ignored_sites="<<result.ignored_sites<<'\n';
                if(result.ignored_sites)
                    std::cerr<<"WARNING: "<<result.ignored_sites<<" SDD sites outside corresponding reference chromosome ignored\n";
                line_weights_in_cell_files[cell]=std::move(result.weights);
                if(sdd_maps) genomes.emplace(name,std::move(result.records));
                std::cout<<"\n Built damage genomes of "<<cell+1<<" cells \n";
            }
            first+=count;
        }
        std::cout<<"\n Building of all the damaged cell genomes is now complete \n";
    } else std::cerr<<"\n WARNING: The SDD files provided have invalid (empty) damage data.\n";
    // Template owner stays alive through all ART tasks.
    //-------------- Stage 4: Integrating ART pipeline -----------------//
    
    // Randomly sample 'num_of_cells_to_sequence' from 'num_of_cells_in_sample'. First generate a random number in the range of number of cells in sample. If that number is less than the number of damaged cells, then add the 
    // damaged cell fasta filename to the list. If that cell is already added, then repeat. If the random number is greater than the num of damaged cells, then add the undamaged fasta filename to the list. 
    std::vector<std::string> cellGenomes_to_be_sequenced{};                                                     // Vector to store the fasta filenames of the cells to be sequenced
    std::vector<std::vector<double>> line_weights_in_cell_to_seq{};                                             // Vector to store the vector that contains the weights of each line in the cell's fasta file that will be sequenced in order. Weighted according to the segment length
    while (cellGenomes_to_be_sequenced.size() < static_cast<size_t>(parameters.get_num_of_cells_to_sequence())){// Iterate till enough number of cells are randomly sampled from the pool of cells for sequencing    
        int cell_id = rng::rand_int(1, parameters.get_num_of_cells_in_sample());                                // Randomly pick an ID for a cell to be sequenced from the sample     
        if (cell_id <= SDDdata.get_num_of_damagedCells_toBuild()){                                              // If the ID corresponds to a damaged cell, then
            std::string damaged_fasta_filename = "Damaged_cell_" + std::to_string(cell_id) + ".fa";
            if (std::find(cellGenomes_to_be_sequenced.begin(), cellGenomes_to_be_sequenced.end(), damaged_fasta_filename) != cellGenomes_to_be_sequenced.end()){
                continue;                                                                                       // Check if the filename is already in the vector. If yes, continue and pick another cell ID
            }else{
                cellGenomes_to_be_sequenced.push_back(damaged_fasta_filename);                                  // Else, add the corresponding damaged cell name to the list
                line_weights_in_cell_to_seq.push_back(line_weights_in_cell_files[cell_id-1]);                   // Add the line weight vector of each damaged cell to the list
            }
        }
        //for mutation mode we just read a different parameter
        else if (mutations_enabled && cell_id <= parameters.get_number_of_cells_to_mutate()){                                        // If the ID corresponds to a damaged cell, then
            std::string mutated_fasta_filename = "Mutated_cell_" + std::to_string(cell_id) + ".fa";
            if (std::find(cellGenomes_to_be_sequenced.begin(), cellGenomes_to_be_sequenced.end(), mutated_fasta_filename) != cellGenomes_to_be_sequenced.end()){
                continue;                                                                                       // Check if the filename is already in the vector. If yes, continue and pick another cell ID
            }else{
                cellGenomes_to_be_sequenced.push_back(mutated_fasta_filename);                                  // Else, add the corresponding damaged cell name to the list
                line_weights_in_cell_to_seq.push_back(line_weights_in_cell_filesX[cell_id-1]);                   // Add the line weight vector of each damaged cell to the list
            }
        }
        else{                                                                                                  // If the picked cell ID is beyond the number of damaged cells, add undamaged genome fasta to the list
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

    // Remove the temporary directory (temp) that stores the fasta file once processing is done
    remove_directory(tempFolderPath); 
} catch (const std::exception& error) {
    std::cerr << "\nERROR: " << error.what() << '\n';
    return EXIT_FAILURE;
}
