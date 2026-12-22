#ifndef SEQUENCING_H
#define SEQUENCING_H

#include "parameter_handler.h"
#include "genome_edit_map.h"
#include "thread_pool.h"

#include <iostream>
#include <string>
#include <vector>

namespace radiseq {
const char* fastq_mode(NGSParameters&);
}

void single_cell_sequencing(NGSParameters&, const std::vector<std::string>&,
                            const radiseq::GenomeRegistry* = nullptr, radiseq::ThreadPool* = nullptr);
void bulk_cell_sequencing(NGSParameters&, const std::vector<std::string>&,
                          const std::vector<std::vector<double>>&, long,
                          const radiseq::GenomeRegistry* = nullptr, radiseq::ThreadPool* = nullptr);

#endif