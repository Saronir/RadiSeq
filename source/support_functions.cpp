#include "support_functions.h"
#include "random_generator.h"
#include "summary_report.h"

#include <iostream>
#include <string>
#include <sstream>
#include <sys/types.h>
#include <dirent.h>
#include <unistd.h>
#include <cstdio>
#include <algorithm>
#include <zlib.h>
#include <stdexcept>
#include <cmath>
#include <bitset>
#include <sys/statvfs.h>
#include <limits>
#include <cerrno>
#include <cstring>



//------------------------------------------------------------------------------------------------------
// This function is used to print the ASCII-art name of the program in the beginning of the output. (Font:Roman)
//------------------------------------------------------------------------------------------------------
void ascii_art(){
std::cout<<"|------------------------------------------------------------------------------------------------------|\n"
         <<"|                                                                                                      |\n"
         <<"|                                                                                                      |\n"
         <<"|                                                                                                      |\n"
         <<"|               ooooooooo.                   .o8   o8o   .oooooo..o                                    |\n"                      
         <<"|               `888   `Y88.                \"888   `\"'  d8P'    `Y8                                    |\n"          
         <<"|                888   .d88'  .oooo.    .oooo888  oooo  Y88bo.       .ooooo.   .ooooo oo               |\n"
         <<"|                888ooo88P'  `P  )88b  d88' `888  `888   `\"Y8888o.  d88' `88b d88' `888                |\n"
         <<"|                888`88b.     .oP\"888  888   888   888       `\"Y88b 888ooo888 888   888                |\n"
         <<"|                888  `88b.  d8(  888  888   888   888  oo     .d8P 888    .o 888   888                |\n"
         <<"|               o888o  o888o `Y888\"\"8o `Y8bod88P\" o888o 8\"\"88888P'  `Y8bod8P' `V8bod888                |\n"
         <<"|                                                                                   888.               |\n"
         <<"|                                                                                   8P'                |\n"
         <<"|                                                                                   \"                  |\n"
         <<"|                                                                                                      |\n" 
         <<"|                                                                                                      |\n"
         <<"|                                                                                                      |\n"
         <<"|------------------------------------------------------------------------------------------------------|\n";
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function will check if the argument passed to the main function is appropriate. One and only 
// argument corresponding to the path to the user-defined parameter file is expected. If there are
// no arguments, more than one arguments, or an incorrect filepath: print error and exit. Else continue
//------------------------------------------------------------------------------------------------------
void checkArgument(int argc, char** argv){
    if (argc < 2){
        std::cerr<< "\n ERROR: A Parameter file is expected as an argument\n";
        exit(EXIT_FAILURE);
    }
    else if(argc > 2){
        std::cerr<< "\n ERROR: More than one argument is given\n"
                 << " (Expected: "<<argv[0]<<" path_to_ParameterFile.txt)\n";
        exit(EXIT_FAILURE);
    }
    else{
        std::cout<< "\n Parameter file specified is : "<<argv[1]<<'\n';
    } 
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function will convert any string to lowecase
//------------------------------------------------------------------------------------------------------
std::string lowercaseString(std::string* Pstr){
    std::string str{*Pstr};                                                 // Temporary variable to hold a string
    std::transform(str.begin(), str.end(), str.begin(),                                             
                    [](unsigned char c){return std::tolower(c);});
    return(str);
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function will convert any string referenced to uppercase
//------------------------------------------------------------------------------------------------------
void uppercaseString(std::string& str){
    std::transform(str.begin(), str.end(), str.begin(),                                             
                    [](unsigned char c){return std::toupper(c);});
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function will compare two strings passed in a case-insensitive manner
//------------------------------------------------------------------------------------------------------
bool compareStrings(const std::string* str1, const std::string* str2){
    return lowercaseString(const_cast<std::string*>(str1)) == lowercaseString(const_cast<std::string*>(str2));
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function can be used to convert any string that has dilimiter seperated tokens into a vector
// eg: "This,is,an,example" is a seperatedString with 4 tokens delimited with ','. When passed to this
// function, we get a vector ["This","is","an","example"]
// We are using template specialization to perform different tasks depending on the type of the vector
// so that we can convert "0.5, 0.6" --> [0.5,0.6] as well. 
// If the same vector is passed twice, the second set of string values will be overwritten to the vector
//------------------------------------------------------------------------------------------------------
template<>  // template to follow if type of the vector is string
void stringToVec(char delimiter, std::string* seperatedString, std::vector<std::string>& vec){
    std::istringstream ss(*seperatedString);
    std::string token;
    vec.clear();                                                            // empty the vector to hold new data if the same vector is passed twice (not empty)
    while (std::getline(ss, token, delimiter)){
        token.erase(0, token.find_first_not_of(" "));                       // removing leading whitespaces from token
        token.erase(token.find_last_not_of(" ")+1);                         // removing trailing whitespaces from token
        vec.push_back(token);                                               // a string is pushed back
    }
}
template<>  // template to follow if type of the vector is double
void stringToVec(char delimiter, std::string* seperatedString, std::vector<double>& vec){
    std::istringstream ss(*seperatedString);
    std::string token;
    vec.clear();                                                            // empty the vector to hold new data if the same vector is passed twice (not empty)
    while (std::getline(ss, token, delimiter)){
        token.erase(0, token.find_first_not_of(" "));                       // removing leading whitespaces from token
        token.erase(token.find_last_not_of(" ")+1);                         // removing trailing whitespaces from token
        vec.push_back(std::stod(token));                                    // a double is pushed back
    }
}
template<>  // template to follow if type of the vector is int
void stringToVec(char delimiter, std::string* seperatedString, std::vector<int>& vec){
    std::istringstream ss(*seperatedString);
    std::string token;
    vec.clear();                                                            // empty the vector to hold new data if the same vector is passed twice (not empty)
    while (std::getline(ss, token, delimiter)){
        token.erase(0, token.find_first_not_of(" "));                       // removing leading whitespaces from token
        token.erase(token.find_last_not_of(" ")+1);                         // removing trailing whitespaces from token
        vec.push_back(std::stoi(token));                                    // an int is pushed back
    }
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function will randomly remove an element from the vector passed. One an only one element will
// be removed from the vector
//------------------------------------------------------------------------------------------------------
template<> // Template for integer vector
void removeAnElement(std::vector<int>& vec){
    if(vec.empty()){
        std::cerr<<"\n ERROR: Vector passed to remove an element is empty\n";
        return;
    }
    int indexToRemove = rng::rand_int(0, (static_cast<int>(vec.size())-1)); // Random index to remove. Index of a vector of size 10 goes from 0-9
    vec.erase(vec.begin() + indexToRemove);
}
template<> // Template for long vector 
void removeAnElement(std::vector<long>& vec){
    if(vec.empty()){
        std::cerr<<"\n ERROR: Vector passed to remove an element is empty\n";
        return;
    }
    int indexToRemove = rng::rand_int(0, (static_cast<int>(vec.size())-1));
    vec.erase(vec.begin() + indexToRemove);
}
template<> // Template for string vector 
void removeAnElement(std::vector<std::string>& vec){
    if(vec.empty()){return;}if(vec.empty()){
        std::cerr<<"\n ERROR: Vector passed to remove an element is empty\n";
        return;
    }
    int indexToRemove = rng::rand_int(0, (static_cast<int>(vec.size())-1));
    vec.erase(vec.begin() + indexToRemove);
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function will check if the two integer numbers passed are between two same consecutive elements
// of the vector provided. i.e, if vec=[10,20,30,40], and num1=12 and num2=15, since both these numbers
// are between 10 and 20 (two same consecutive elements), function will return True. 
//------------------------------------------------------------------------------------------------------
bool is_nums_in_same_interval(const std::vector<long>& vec, int num1, int num2){
    for (size_t i = 0; i<vec.size(); i++){
        if((i+1)<vec.size()){                                               // Proceed only if it is not the last element in the vector
            if ((num1>vec[i] && num1<vec[i+1]) && (num2>vec[i] && num2<vec[i+1])){
                return true;                                                // True if num1 and num2 are between same consecutive elements
            }
        }
    }
    return false;
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function will first sort the vector passed and then remove any duplicates if there is any
//------------------------------------------------------------------------------------------------------
void sortNremoveDuplicates_inVector(std::vector<long>& vec){
    std::sort(vec.begin(), vec.end());                                      // Sort the vector

    auto last = std::unique(vec.begin(), vec.end());                        // Remove adjacent duplicates
    vec.erase(last, vec.end());                                             // Erase the duplicates
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function will remove a non-empty directory and it's contents
//------------------------------------------------------------------------------------------------------
void remove_directory(const std::string& path){
    DIR* dir = opendir(path.c_str());
    if (dir == nullptr){                                                    // Directory does not exist or cannot be opened
        return;
    }

    struct dirent* entry;
    while ((entry = readdir(dir)) != nullptr){
        std::string filename = entry->d_name;
        if (filename != "." && filename != ".."){
            std::string filepath = path + "/" + filename;
            if (entry->d_type == DT_DIR){
                remove_directory(filepath);                                 // Recursively remove subdirectories
            } else{
                remove(filepath.c_str());                                   // Remove regular files
            }
        }
    }

    closedir(dir);
    rmdir(path.c_str());                                                    // Remove the directory itself
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// Estimate additional storage before each stage. Known mmap reservations are
// required; estimates involving unknown future compression and mutation growth are advisory.
//------------------------------------------------------------------------------------------------------
namespace {
long long checked_storage_number(long double n) {
    if (!std::isfinite(n) || n < 0 ||
        n >= static_cast<long double>(std::numeric_limits<long long>::max()))
        throw std::runtime_error("Storage estimate exceeds supported range");
    return static_cast<long long>(std::ceil(n));
}
}

long long estimateReadCount(double coverage, long double genome_bases,
        int read_length, bool paired, bool bulk, std::size_t records) {
    if (read_length < 1 || !std::isfinite(coverage) || coverage < 0 ||
        !std::isfinite(genome_bases) || genome_bases < 0)
        throw std::runtime_error("Invalid storage estimate inputs");
    const long double reads=static_cast<long double>(coverage)*genome_bases/read_length;
    // Bulk rounds the total once and truncates to complete pairs. Single-cell
    // rounds per record; each record may contribute one extra read for PE.
    if (bulk) {
        const auto rounded=checked_storage_number(std::round(reads));
        return paired ? rounded/2*2 : rounded;
    }
    return checked_storage_number(reads+(paired ? static_cast<long double>(records) : 0));
}

StorageEstimate estimateStorage(long long template_bytes, int damaged_cells,
        int mutated_cells, long double read_target, int read_length) {
    if (template_bytes < 0 || damaged_cells < 0 || mutated_cells < 0 || read_length < 1)
        throw std::runtime_error("Invalid storage estimate inputs");
    StorageEstimate e;
    e.required_scratch=checked_storage_number((static_cast<long double>(template_bytes)+10000)*damaged_cells);
    // Mutations can grow or shrink the genome; its exact size is not known yet.
    e.estimated_mutated_fasta=checked_storage_number(static_cast<long double>(template_bytes)*mutated_cells);
    e.estimated_reads=checked_storage_number(read_target);
    e.estimated_fastq=checked_storage_number(static_cast<long double>(e.estimated_reads)*(2.0L*read_length+96));
    return e;
}

void checkStorageSize(const std::string& directory, const StorageEstimate& e, const std::string& phase) {
    const auto estimated_total=checked_storage_number(static_cast<long double>(e.required_scratch)+
        e.estimated_mutated_fasta+e.estimated_fastq);
    std::cout << "\n Storage preflight (" << phase << "): additional mmap reservation "
              << formatBytes(e.required_scratch) << ", estimated mutation FASTAs "
              << formatBytes(e.estimated_mutated_fasta) << ", estimated raw-equivalent FASTQ "
              << formatBytes(e.estimated_fastq) << " (" << e.estimated_reads << " reads)\n";
    struct statvfs fs{};
    if (statvfs(directory.c_str(), &fs) != 0) {
        std::cerr << " WARNING: cannot query available storage: " << std::strerror(errno) << '\n';
        return;
    }
    const long double available=static_cast<long double>(fs.f_bavail)*fs.f_frsize;
    std::cout << " Additional estimated space: " << formatBytes(estimated_total)
              << "; available: " << formatBytes(static_cast<long long>(std::min(
                  available,static_cast<long double>(std::numeric_limits<long long>::max()-1)))) << '\n';
    if (available < e.required_scratch)
        throw std::runtime_error("Inadequate storage space for required mmap reservation ("+phase+")");
    // Compression effectiveness, mutation growth and damaged FASTA expansion
    // are not known in advance. Do not reject viable compressed runs based on
    // an uncompressed estimate alone. Actual mmap allocation/write errors fail.
    if (available < estimated_total)
        std::cerr << " WARNING: free space below raw-equivalent estimate; actual consumption"
                     " depends on compression and genome changes.\n";
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// Function takes the number of bytes as input and returns a string representing the formatted size.
// The function calculates the appropriate suffix (e.g., B, KB, MB, etc.) based on powers of 1024
//------------------------------------------------------------------------------------------------------
std::string formatBytes(long long bytes){
    const int base = 1024;
    const char* suffixes[] = {"B", "KB", "MB", "GB", "TB", "PB", "EB", "ZB", "YB"};
    if (bytes == 0){
        return "0 B";                                                                                   // Handle special case of 0 bytes
    }
    int index = static_cast<int>(std::log(bytes) / std::log(base));
    double value = bytes / std::pow(base, index);

    std::ostringstream oss;
    oss << std::fixed << value;
    std::string formattedValue = oss.str();

    formattedValue.erase(formattedValue.find_last_not_of('0') + 1, std::string::npos);                  // Trim trailing zeros
    if (formattedValue.back() == '.'){
        formattedValue.pop_back();                                                                      // Remove decimal point if no fractional part
    }

    return formattedValue + " " + suffixes[index];
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// Function takes string data and return compressed string instead. This function is needed to create a 
// gzip text file
//------------------------------------------------------------------------------------------------------
void compressStringData(const std::string& input, std::string& output){
    const size_t CHUNK_SIZE = 16384;                                                                    // Chunk size for compressing data
    z_stream strm;                                                                                      // Temporary compression stream object to hold the state information for the compression    
    strm.zalloc = Z_NULL;
    strm.zfree = Z_NULL;
    strm.opaque = Z_NULL;

    if (deflateInit2(&strm, Z_DEFAULT_COMPRESSION, Z_DEFLATED, 15 | 16, 8, Z_DEFAULT_STRATEGY) != Z_OK){// Initiate compression stream with necessary flags
        throw std::runtime_error("Failed to initialize zlib");
    }

    strm.next_in = (Bytef*)input.data();                                                                // Setting the input data
    strm.avail_in = input.size();                                                                       // Setting the size of the input data

    do{                                                                                                 // This is the loop that performs the compression
        char out[CHUNK_SIZE];
        strm.next_out = reinterpret_cast<Bytef*>(out);
        strm.avail_out = CHUNK_SIZE;

        if (deflate(&strm, Z_FINISH) == Z_STREAM_ERROR){
            deflateEnd(&strm);
            throw std::runtime_error("Failed to compress string");
        }

        size_t compressedBytes = CHUNK_SIZE - strm.avail_out;
        if (compressedBytes > 0) {
            output.append(out, compressedBytes);
        }
    } while (strm.avail_out == 0);                                                                      // The loop continues until strm.avail_out becomes non-zero, indicating that there is still space in the output buffer

    deflateEnd(&strm);                                                                                  // Release resources associated with the compression stream
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// Function takes the arguments: beta value, minimum and maximum bounds and the mode value of a beta distribution
// you want to create and generate a vector containing normalized probaility densities of each value between the bounds.
// The returned weight vector will have probabilities for each integer value between minimum and maximum bounds in order.
// eg: if the bound is [50,150], then generated vector will have 100 elements corresponding to the probabilities
// for 51,52,23...150 according to the beta distribution described by the beta value and mode.
//------------------------------------------------------------------------------------------------------
std::vector<double> beta_distribution_proabalities(double beta, int minSize, int maxSize, double realMode){
    int steps = maxSize - minSize;                                                                      // Determine how many integer steps are between max and min values
    double stepSize = 1.0/steps;                                                                        // The step size for these many steps in the interval [0,1] is range/steps
    double betaMode = static_cast<double>(realMode-minSize)*stepSize;                                   // Determine where the mode should be in the range [0,1] if actual mode in range [min,max] is known
    double alpha =  ((-betaMode*beta)+(2*betaMode)-1)/(betaMode-1);                                     // For a beta distribution Mode = (a-1)/(a+b-2). This equation can be used to find alpha (a)
    
    std::vector<double> weights(steps, 0.0);                                                            // Temporary vector to store the normalized probabilities for each integer value corresponding to each step
    double multiplier = std::tgamma(alpha+beta)/(std::tgamma(alpha)*std::tgamma(beta));                 // This is the multiplier constant in the beta probability density function
    double totalWeight{0};                                                                              // Temporary value to hold the sum of of probability densities to use for normalization later
    for(int i=0; i<steps; i++){
        double x = i*stepSize;                                                                          // Determine the value each x values (steps) in range [0,1] with the given step size
        weights[i] = multiplier * std::pow(x,(alpha-1)) * std::pow((1-x),(beta-1));                     // Beta PDF:  f(x) = Const * x^(q-1) * (1-x)^(b-1)
        totalWeight += weights[i];                                                                      // Get the total
    }
    
    for(double& weight : weights){                                                                      // Normalize the Beta PDF to have the integral under the curve to be 1
        weight/=totalWeight;                                        
    }
    return(weights);                                                                                    // Return the normalized probability vector 
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// This function expect a vector as an arguement that has even number of elements in it. The function
// will calculate the average of all the elements in odd indices (every second element in the list).
//------------------------------------------------------------------------------------------------------
double averageOfEverySecond(const std::vector<double>& vec){
    if(vec.size()<2){                                                                                   // If there is only one element in the vector passed, print error and return 0
        std::cerr << "\nERROR: Vector passed to \'averageOfEverySecond\' function has only one element" << std::endl;
        return 0.0;
    }

    double sum{0.0};                                                                                    // Temporary variable to hold the total value
    int count = static_cast<int>(vec.size())/2;                                                         // Temporary variable to hold the count of elements

    for(size_t i=1; i<vec.size(); i+=2){                                                                // Iterate over odd indices directly
        sum += vec[i];                                                                                  // Sum of all odd indiced elements
    }

    return(sum/count);                                                                                  // Return the average
}
//------------------------------------------------------------------------------------------------------



//------------------------------------------------------------------------------------------------------
// These functions are part of the GCBias class. They are used to obtain the bias in sequencing
// according to the GC content in a chromosome segment. set_GCbias_slope and set_GCbias_peak functions
// will set slope and peak value of the triangular function. The get_GCfraction function will find the 
// GC fractoin in a chromosome segment seq that is passed over bins of size specified by the read_length
// and the get_GCbias function will actually apply the point-slope formula of lines that correspond to 
//the increasing and decreasing segments of the triangle.
//------------------------------------------------------------------------------------------------------
double GCBias::slope = 0.0;                                                                             // Initialization of static variables
double GCBias::peak = 0.0;
int GCBias::bin_size = 0.0;

void GCBias::set_GCbias_binSize(int GC_binSize){                                                        // Function to set the bin size over which GC fraction will be determined
    bin_size = GC_binSize;                                                                              // Set the bin size to be equal to the read size 
}
void GCBias::set_GCbias_slope(double degree_of_GC_bias){                                                // Function to set the slope (m) value to the degree of GC bias user provided
    slope = degree_of_GC_bias;
}
double GCBias::get_GCbias_slope(){                                                                      // Function to get the slope previously set               
    return slope;
}
void GCBias::set_GCbias_peak(double mean_GC_content){                                                   // Function to set the peak (X1) of the triangular bias function at the mean GC content
    peak = mean_GC_content;
}
double GCBias::get_GCfraction(const std::string& sequence){
    std::size_t gc=0, known=0;
    for (char base: sequence) {
        if (base=='C' || base=='G') { ++gc; ++known; }
        else if (base=='A' || base=='T') ++known;
    }
    return known ? static_cast<double>(gc)/known : 0.0;
}

double GCBias::get_GCbias(double GC_content){                                                           // Get the bias value from the traingualar bias function specified by the slope and peak
    double bias{0};                                                                                     // Variable to hold the y value in the line equation
    if(GC_content<=peak){                                                                                // For x <= X1
        bias = (slope*(GC_content-peak)*100)+1;                                                          // y = m(x-X1) + Y1 ; point-slope equation. (X1,Y1) is the peak value. Multiplying with 100 extends x range from [0,1] to [0,100]; gives slope more sensitivity
    }else{                                                                                              // For x > X1
        bias = (-slope*(GC_content-peak)*100)+1;                                                         // y = -m(x-X1) + Y1 ; Y1 = 1, which is the peak bias
    }
    return std::max(bias, 0.0);                                                                         // Ensure bias is non-negative
}
//------------------------------------------------------------------------------------------------------