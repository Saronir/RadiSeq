#ifndef FASTAFILE_HANDLER_H
#define FASTAFILE_HANDLER_H

#include <cstddef>
#include <string>
#include <vector>

#include "sddfile_handler.h"
#include "genome_edit_map.h"

long buildUndamagedGenomeTemplate_MM(char*, std::size_t, int, int, const std::string*,
                                     std::vector<double>&, double*, int, int unpaired_chromosomes = 2);
double getReverseComplementarySeq(const std::string&, std::string&, int GC_binSize = 0,
                                  std::size_t* known_bases = nullptr); // GC_binSize is optional

namespace radiseq {
std::size_t reference_template_bytes(const std::vector<long>& chromosome_lengths);

struct SddGenome {
    GenomeRecords records;
    std::vector<double> weights;
    std::size_t ignored_sites = 0;
};

SddGenome build_sdd_edit_map(const GenomeRecords&, const SddDamageSet&);
void write_genome_fasta(const std::string&, const GenomeRecords&);
} // namespace radiseq

std::vector<double> buildMutatedCellGenome_from_MM(const std::string&, const std::string&,
                                                   const std::string&, const radiseq::GenomeRecords&,
                                                   long, NGSParameters&, radiseq::GenomeRecords*);
std::string generateDNA(int);
std::string reverseComplement(const std::string&);
std::string forwardComplement(const std::string&);

#endif