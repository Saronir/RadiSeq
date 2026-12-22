#include "fasta_bytes.h"
#include "sddfile_handler.h"
#include "fileio.h"
#include "support_functions.h"
#include "random_generator.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <random>
#include <stdexcept>
#include <cctype>
#include <set>

// Default constructor
NGSsdd::NGSsdd(): num_of_SDDs(0),num_of_exposures(0),num_of_damagedCells_toBuild(0),num_chroms(0) {}

// Reuse the raw-file identity scan so that layout and identity agree.
void NGSsdd::initialize_reference_layout(NGSParameters& p,
                                         const std::vector<std::pair<std::string, long>>& records) {
    const auto& mode = p.get_simulation_mode();
    std::vector<long> sizes;
    sizes.reserve(records.size());
    for (const auto& record : records)
        sizes.push_back(record.second);
    if (sizes.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / 2))
        throw std::runtime_error("Too many FASTA records");
    const auto unpaired = static_cast<std::size_t>(mode.unpaired_chromosomes);
    if (mode.ploidy == "haploid") {
        chrom_mapping_type = 0;
        chrom_size_bp = sizes;
    } else {
        if (unpaired >= sizes.size())
            throw std::invalid_argument("Diploid FASTA requires at least one paired chromosome record");
        const auto paired = sizes.size() - unpaired;
        chrom_mapping_type = mode.chromosome_order == "paired" ? 1 : 2;
        if (chrom_mapping_type == 1)
            for (std::size_t i = 0; i < paired; ++i) {
                chrom_size_bp.push_back(sizes[i]);
                chrom_size_bp.push_back(sizes[i]);
            }
        else
            for (int copy = 0; copy < 2; ++copy)
                chrom_size_bp.insert(chrom_size_bp.end(), sizes.begin(), sizes.begin() + paired);
        chrom_size_bp.insert(chrom_size_bp.end(), sizes.begin() + paired, sizes.end());
    }
    num_chroms = static_cast<int>(chrom_size_bp.size());
    set_chrom_end_loc();
}

//--------------------------------------------------------------------------------------------
// This function processes all the SDD files given by the user
//--------------------------------------------------------------------------------------------
void NGSsdd::process_sddfile(NGSsdd& SDDdata, NGSParameters& parameter){

    // function returns a pointer to a vector holding SDD file paths. Therefore, de-reference the pointer to get the actual vector object
    const std::vector<std::string>& sdd_paths = parameter.get_sddfile_path();                          
    if(sdd_paths.empty()) throw std::runtime_error("No SDD file paths");
    set_num_of_SDDs(sdd_paths.size());                                                                  // number of SDD files passed
    std::vector<int> exposure_count_vector;                                                             // vector to hold number of exposures from all SDDs
    exposureLine_vec.resize(get_num_of_SDDs());                                                         // vector to hold vectors of line numbers that corresponds to new exposures. It will store one vector for every SDD file
    
    for (int i=0; i<get_num_of_SDDs(); i++){
        bool readFullHeader = (i == 0);                                                                 // True for the first iteration only
        readSDDfileHeader(&sdd_paths[i], SDDdata, readFullHeader);                                      // full header will be read only for the first SDD file, otherwise only the dose is read
        exposure_count_vector.push_back(countExposuresSDD(&sdd_paths[i], exposureLine_vec[i]));         // count exposure in each SDD one by one and also store the line numbers of each new exposure
    }
    set_num_of_exposures(*std::min_element(exposure_count_vector.begin(), exposure_count_vector.end()));// find the least (common) number of exposures in all SDD(s) to merge 
    // If there are unequal number of exposure data entries (runs) in SDDs that there is to combine, print warning
    if(!(std::adjacent_find(exposure_count_vector.begin(), exposure_count_vector.end(), std::not_equal_to<int>()) == exposure_count_vector.end())){
        std::cerr<<"\n WARNING: The number of exposures in multiple SDD files you have provided to merge damages are not the same.\n"
        <<" RadiSeq will only merge exposures that are present in all SDD files and ignore the rest of the data.\n"
        <<" ---- Found "<<get_num_of_exposures()<<" exposure data to merge from SDDs ----- \n";
    }
    if(parameter.get_num_of_cells_to_sequence()<get_num_of_exposures()){                                // Check if the number of cells we want to sequence is less than the number of cells we have in the SDD file
        set_num_of_damagedCells_toBuild(parameter.get_num_of_cells_to_sequence());                      // if true, build only the required number of damaged cell genomes
    }else{
        set_num_of_damagedCells_toBuild(get_num_of_exposures());                                        // otherwise build all the damaged cell genomes in the SDD file
    }
    if(parameter.get_adjust_damages_with_actual_dose()){                                                // if adjust damages with actual dose flag is ON, read actual dose values
        // function returns a pointer to a vector holding actual dose file paths. Therefore, de-reference the pointer to get the actual vector object
        const std::vector<std::string>& actualdose_paths = *parameter.get_actual_dosefile_path();       
        for(int i=0; i<get_num_of_SDDs(); i++){
            actual_dose_delivered.push_back(readActualDosefile(&actualdose_paths[i], get_num_of_exposures()));
        }
    }
    lines_read_sdd.resize(get_num_of_SDDs());                                                           // one value each for every SDD 
    for (size_t i = 0; i < lines_read_sdd.size(); i++){                                                 // initiating the vector with empty values
        lines_read_sdd[i] = std::streampos(std::streamoff(0));                                          // streamoff(0) is setting the position to be at the beginning of the stream
    }

}
//--------------------------------------------------------------------------------------------



//--------------------------------------------------------------------------------------------
// set_ functions to set SDD data variable values
//--------------------------------------------------------------------------------------------
void NGSsdd::set_num_of_SDDs(int sddValue){
    num_of_SDDs = sddValue;
}
void NGSsdd::set_num_of_exposures(int sddValue){
    num_of_exposures = sddValue;
}
void NGSsdd::set_num_of_damagedCells_toBuild(int sddValue){
    num_of_damagedCells_toBuild = sddValue;
}
void NGSsdd::set_expected_dose_gy(std::string* sddField){
    std::vector<std::string> temp_vec;                                                                  // Temporary vector to hold stringToVec function return
    stringToVec(',', sddField, temp_vec);                                                               // Converts comma-seperated sddField to temp_vec
    if(temp_vec.size()<2) throw std::runtime_error("Missing SDD dose");
    const double dose=std::stod(temp_vec[1]);
    if(!std::isfinite(dose)||dose<0) throw std::runtime_error("Invalid SDD expected dose");
    expected_dose_gy.push_back(dose);                                                // Obtain the dose value and convert string to double
}

void NGSsdd::set_chrom_size_bp(std::string* field) {
    std::vector<std::string> tokens;
    stringToVec(',', field, tokens);
    if (tokens.size() < 3)
        throw std::runtime_error("Missing SDD chromosome sizes");
    const int count = std::stoi(tokens[1]);
    if (count < 1 || tokens.size() != static_cast<std::size_t>(count) + 2)
        throw std::runtime_error("SDD chromosome count mismatch");
    std::vector<long> sizes;
    for (int i = 0; i < count; ++i) {
        const long double bases = std::round(std::stold(tokens[i + 2]) * 1e6L);
        if (!std::isfinite(bases) || bases < 1 || bases > std::numeric_limits<long>::max())
            throw std::runtime_error("Invalid SDD chromosome length");
        sizes.push_back(static_cast<long>(bases));
    }
    if (!chrom_size_bp.empty() && sizes != chrom_size_bp)
        throw std::runtime_error("Merged SDD files use different chromosome sizes or ordering");
    chrom_size_bp = std::move(sizes);
}

void NGSsdd::set_cell_ploidy_and_chrom_mappping(std::string*) {
    num_chroms = static_cast<int>(chrom_size_bp.size());
    // Retain the previous duplicated-autosome mapping convention.
    if (num_chroms >= 2 && chrom_size_bp[0] == chrom_size_bp[1])
        chrom_mapping_type = 1;
    else if (num_chroms >= 4 && chrom_size_bp[0] == chrom_size_bp[num_chroms / 2 - 1])
        chrom_mapping_type = 2;
    else
        chrom_mapping_type = 0;
    set_chrom_end_loc();
}

void NGSsdd::set_chrom_end_loc() {
    chrom_end_loc.assign(1, 0);
    long end = 0;
    for (auto length : chrom_size_bp) {
        if (length > std::numeric_limits<long>::max() - end)
            throw std::overflow_error("SDD genome length overflow");
        end += length;
        chrom_end_loc.push_back(end);
    }
}
void NGSsdd::set_lines_read_sdd(std::streampos sddPos, int sddfilenumber){
    lines_read_sdd[sddfilenumber] = sddPos;                                                             // Update the position in SDD file
}
int NGSsdd::get_num_of_SDDs(){
    return(num_of_SDDs);
} 
int NGSsdd::get_num_of_exposures(){
    return(num_of_exposures);
} 
int NGSsdd::get_num_of_damagedCells_toBuild(){
    return(num_of_damagedCells_toBuild);
}
const std::vector<std::vector<double>>* NGSsdd::get_actual_dose_delivered(){
    return(&actual_dose_delivered);
}
double NGSsdd::get_expected_dose_gy(int sdd_index){
    return(expected_dose_gy[sdd_index]);
}
const std::vector<long>* NGSsdd::get_chrom_size_bp(){
    return(&chrom_size_bp);
}
int NGSsdd::get_chrom_mapping(){
    return(chrom_mapping_type);
}
int NGSsdd::get_num_chrom(){
    return(num_chroms);
}
const std::vector<long>* NGSsdd::get_chrom_end_loc(){
    return(&chrom_end_loc);
}
long NGSsdd::get_sdd_genome_length(){
    return(chrom_end_loc.back());                                                                       // Return the last element of the vector
}
std::vector<std::streampos>* NGSsdd::get_lines_read_sdd(){
    return(&lines_read_sdd);
}
std::streampos NGSsdd::get_exposureLines(int fileNumber, int exposureNumber){
    int vec_size = static_cast<int>(exposureLine_vec[fileNumber].size());
    std::streampos value;
    if(exposureNumber<vec_size){                                                                        // Since the index starts from 0 - vec_size-1, if the index given is within the limit, all ok
        value = exposureLine_vec[fileNumber][exposureNumber];
    }else{                                                                                              // If the index is out of bounds, then get the file end position
        value = exposureLine_vec[fileNumber][vec_size-1];     
    }
    return(value);                                                                                      // Return the appropriate element in the fileNumber vector
}

namespace {
long checked_integer(const std::string& token) {
    std::size_t used = 0;
    const long value = std::stol(token, &used);
    while (used < token.size() && std::isspace(static_cast<unsigned char>(token[used])))
        ++used;
    if (used != token.size())
        throw std::runtime_error("Invalid integer in SDD damage record: " + token);
    return value;
}
} // namespace

namespace radiseq {
void parse_sdd_damage_line(const std::string& line, const std::vector<long>& sizes,
                           SddDamageSet& result) {
    auto text = line;
    std::vector<std::string> fields, chrom, hits, parts;
    stringToVec(';', &text, fields);
    if (fields.size() < 7)
        throw std::runtime_error("SDD damage record has fewer than seven fields");
    stringToVec(',', &fields[2], chrom);
    if (chrom.size() < 2)
        throw std::runtime_error("Missing SDD chromosome identifier");
    const long chromosome = checked_integer(chrom[1]);
    if (chromosome < 1 || static_cast<std::size_t>(chromosome) > sizes.size())
        throw std::runtime_error("SDD chromosome identifier outside model");
    const long start = checked_integer(fields[3]);
    if (start < 0)
        throw std::runtime_error("Negative SDD damage block coordinate");
    stringToVec('/', &fields[6], hits);
    for (auto& hit : hits) {
        stringToVec(',', &hit, parts);
        if (parts.size() != 3)
            throw std::runtime_error("Malformed SDD damage description");
        const long type = checked_integer(parts[0]), offset = checked_integer(parts[1]),
                   status = checked_integer(parts[2]);
        if (status == 0)
            continue;
        if (status < 0 || type < 1 || type > 4 || offset < 1 ||
            offset - 1 > std::numeric_limits<long>::max() - start)
            throw std::runtime_error("Invalid SDD damage type, status or offset");
        const long local = start + offset - 1;
        if (local < 1 || local > sizes[chromosome - 1])
            throw std::runtime_error("SDD damage coordinate outside model chromosome");
        result[type - 1].emplace_back(static_cast<std::size_t>(chromosome - 1),
                                      static_cast<std::size_t>(local));
    }
}

void thin_sdd_damages(SddDamageSet& damage, double expected, double actual, std::uint32_t seed,
                      std::size_t exposure, std::size_t file) {
    if (!std::isfinite(expected) || !std::isfinite(actual) || expected < 0 || actual < 0)
        throw std::runtime_error("Invalid SDD actual or expected dose");
    if (actual <= expected)
        return; // cannot add damages by thinning, including zero/zero
    std::size_t total = 0;
    for (const auto& group : damage)
        total += group.size();
    const auto requested =
        std::round(static_cast<long double>(total) * (1 - static_cast<long double>(expected) / actual));
    const auto remove = static_cast<std::size_t>(std::min(static_cast<long double>(total), requested));
    std::seed_seq ss{seed,
                     static_cast<unsigned>(exposure),
                     static_cast<unsigned>(static_cast<std::uint64_t>(exposure) >> 32),
                     static_cast<unsigned>(file),
                     static_cast<unsigned>(static_cast<std::uint64_t>(file) >> 32),
                     0x534444U};
    std::mt19937 random(ss);
    // Preserve the old category-uniform, then site-uniform thinning law,
    // without sharing global RNG 0, rejection loops or vector erase shifts.
    for (std::size_t i = 0; i < remove; ++i) {
        std::array<std::size_t, 4> active{};
        std::size_t count = 0;
        for (std::size_t j = 0; j < 4; ++j)
            if (!damage[j].empty())
                active[count++] = j;
        auto& group = damage[active[std::uniform_int_distribution<std::size_t>(0, count - 1)(random)]];
        const auto index = std::uniform_int_distribution<std::size_t>(0, group.size() - 1)(random);
        group[index] = group.back();
        group.pop_back();
    }
}
} // namespace radiseq

radiseq::SddDamageSet NGSsdd::read_exposure(const std::vector<std::string>& paths, std::size_t exposure,
                                            bool adjust_dose, std::uint32_t seed) const {
    radiseq::SddDamageSet result;
    for (std::size_t file = 0; file < paths.size(); ++file) {
        std::ifstream input(paths[file], std::ios::binary);
        if (!input)
            throw std::runtime_error("Cannot read SDD: " + paths[file]);
        const auto begin = exposureLine_vec.at(file).at(exposure),
                   end = exposureLine_vec.at(file).at(exposure + 1);
        input.seekg(begin);
        if (!input || begin < 0 || end < begin)
            throw std::runtime_error("Invalid SDD exposure range");
        radiseq::SddDamageSet part;
        std::string line;
        while (input && input.tellg() >= 0 && input.tellg() < end && std::getline(input, line)) {
            if (line.find_first_not_of(" \t\r") == std::string::npos)
                continue;
            try {
                radiseq::parse_sdd_damage_line(line, chrom_size_bp, part);
            } catch (const std::exception& e) {
                throw std::runtime_error(paths[file] + " exposure " + std::to_string(exposure + 1) +
                                         ": " + e.what());
            }
        }
        if (input.bad())
            throw std::runtime_error("Error reading SDD exposure");
        if (adjust_dose)
            radiseq::thin_sdd_damages(part, expected_dose_gy.at(file),
                                      actual_dose_delivered.at(file).at(exposure), seed, exposure,
                                      file);
        for (std::size_t k = 0; k < 4; ++k)
            result[k].insert(result[k].end(), part[k].begin(), part[k].end());
    }
    for (auto& sites : result) {
        std::sort(sites.begin(), sites.end());
        sites.erase(std::unique(sites.begin(), sites.end()), sites.end());
    }
    return result;
}
