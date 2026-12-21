#ifndef SDDFILE_HANDLER_H
#define SDDFILE_HANDLER_H

#include "parameter_handler.h"
#include <array>
#include <cstdint>
#include <utility>

namespace radiseq {
// (zero-based chromosome index, one-based genomic coordinate).
using SddSite=std::pair<std::size_t,std::size_t>;
// Field 7 categories 1–4: backbone A, base A, base B, backbone B.
using SddDamageSet=std::array<std::vector<SddSite>,4>;
void parse_sdd_damage_line(const std::string&, const std::vector<long>&, SddDamageSet&);
void thin_sdd_damages(SddDamageSet&,double,double,std::uint32_t,std::size_t,std::size_t);
}


class NGSsdd{
    int num_of_SDDs;                                                                 // Variable to hold the number of SDD files/ particles to merge
    int num_of_exposures;                                                            // Variable to hold the number of exposures in SDD. This will be the lowest value among all SDDs
    int num_of_damagedCells_toBuild;                                                 // Variable to hold the number of damaged cells we want to build from all the exposures in the SDD file. This value will be <= num of exposures
    std::vector<std::vector<double>> actual_dose_delivered;                          // Vector that holds vectors than contain actual dose delivered in each exposure for every SDD file
    std::vector<double> expected_dose_gy;                                            // Vector to hold the dose in Gy that was expected to be delivered in each SDD file
    std::vector<long> chrom_size_bp;                                                 // Vector that holds the chromosome length in bp from the MC model
    std::vector<std::streampos> lines_read_sdd;                                      // This vector will hold the location in the SDD file where we last left off; for all SDDs
    std::vector<std::vector<std::streampos>> exposureLine_vec;                       // This vector will hold vectors that has the positions of new exposure data lines in each SDD files. 
    std::vector<long> chrom_end_loc{0};                                              // Vector stores the location of the ends of each chromosome in genome (in unit of bp). First element is zero. 
    int num_chroms;                                                                  // Variable sets the number of chromosomes in the cell model
    int chrom_mapping_type{0};                                                       // 0 if haploid, 1 if chrom mapping is 1,1,2,2......22,22,X,Y; 2 if chrom mapping is 1,2,......22,1,2,......22,X,Y
    //std::vector<long> DNA_breakPoints;                                               // Vector to hold all the DSB locations of each cell at a time


public:
    NGSsdd();                                                                        // Default constructor
    void initialize_reference_layout(NGSParameters&, const std::vector<std::pair<std::string,long>>&);
    void process_sddfile(NGSsdd&, NGSParameters&);                                   // Function to process all the SDD files

    void set_num_of_SDDs(int);                                                       // function to set 'num_of_SDDs'
    int get_num_of_SDDs();                                                           // function to get 'num_of_SDDs'

    void set_num_of_exposures(int);                                                  // function to set 'num_of_exposures'
    int get_num_of_exposures();                                                      // function to get 'num_of_exposures'

    void set_num_of_damagedCells_toBuild(int);                                       // function to set 'num_of_damagedCells_toBuild'
    int get_num_of_damagedCells_toBuild();                                           // function to get 'num_of_damagedCells_toBuild'

    const std::vector<std::vector<double>>* get_actual_dose_delivered();             // function to get 'actual_dose_delivered' vector

    void set_expected_dose_gy(std::string*);                                         // function to set expected dose in Gray value
    double get_expected_dose_gy(int);                                                // function to get expected dose in Gray

    void set_chrom_size_bp(std::string*);                                            // function to set the chromosone sizes in bp from SDD
    const std::vector<long>* get_chrom_size_bp();                                    // function to get 'chrom_size_bp' vector

    void set_cell_ploidy_and_chrom_mappping(std::string*);                           // function to calculate the ploidy of the cell (if there are paired chrosomosomes) and how chrom is arranged in SDD file if paired
    int get_chrom_mapping();                                                         // function to get the chromosome mapping used to generate the SDD file if diploid
    int get_num_chrom();                                                             // functio to get 'num_chroms'

    void set_chrom_end_loc();                                                        // function to set the chromosome end locations
    const std::vector<long>* get_chrom_end_loc();                                    // funtion to get the vector with chromosome end locations
    long get_sdd_genome_length();                                                    // funtion to get the total legth of the genome of the cell model from SDD

    void set_lines_read_sdd(std::streampos, int);                                    // function to set the lines_read_sdd vector
    std::vector<std::streampos>* get_lines_read_sdd();                               // function to get 'ines_read_sdd' vector
    std::streampos get_exposureLines(int, int);                                      // function will return one line position from the vector that stores new expsure lines of each SDD file

    // Read one exposure from all configured SDDs. No shared mutable damage
    // state; each worker owns its vectors and deterministic dose RNG.
    radiseq::SddDamageSet read_exposure(const std::vector<std::string>& paths,
        std::size_t exposure, bool adjust_dose, std::uint32_t seed) const;

};

#endif