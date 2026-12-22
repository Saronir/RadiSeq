#ifndef RADISEQ_INDUCE_SEQ_H
#define RADISEQ_INDUCE_SEQ_H
#include "parameter_handler.h"
#include "sddfile_handler.h"
#include "thread_pool.h"
#include <cstdint>
#include <string>

namespace radiseq {
// Conventional INDUCE-seq (DSB-end capture), ported from KildeaLab/RadiSeq
// a1a7cfcce632ef1973bc143bc118b1be573a246e. One cell task per pool slot.
void run_induce_seq(NGSParameters&, NGSsdd&, ThreadPool&, const std::string& temp,
                    const std::string& parameter_file);
} // namespace radiseq
#endif
