#ifndef ART_FRAMEWORK_H
#define ART_FRAMEWORK_H

#include <map>
#include "quality_distribution.h"
#include <string>
#include <vector>
#include "segment_context.h"

// ART-inspired read generation. Profiles are initialized once; immutable segment contexts are supplied per job;
// workers only read that state and mutate their own per-thread read buffers.
class ART {
    static std::vector<double> read_pair_orientation_dist, read_artifacts_rate_dist;
    static QualityProfile read1_quality_distribution_vec, read2_quality_distribution_vec;
    static double baseCall_error_probability[80];
    static int read_length, GC_binSize;
    static long sample_gc_start(const radiseq::SegmentContext&, long last_start, int threadID);
    static long sample_start(const radiseq::SegmentContext&, long last_start, int threadID);
    static bool allowed_start(const radiseq::SegmentContext&, long position);

    double insertion_rate = 0, deletion_rate = 0;
    std::vector<std::map<int,char>> indel_map_vec;
    std::vector<std::string> read_seq_vec;
    // Per-worker scratch. The input and reverse complement must never alias.
    struct alignas(64) TemplateBuffers {
        std::string bases;
        std::string reverse;
        void reverse_complement();
    };
    std::vector<TemplateBuffers> templates;
    std::vector<std::vector<int>> positions_vec;
    int make_indel_map(int threadID, bool balanced);
    void read_maker(const std::string&, int);
    void generate_chimeric_read(std::string&, int);
public:
    static void initiate_read_generation(int, int, double, double);
    static void set_read_quality_distribution(const std::string&, const std::string&);
    void set_read_error_rates(double, double);
    void initialize_worker_storage(int);
    bool generate_read_with_indel(const radiseq::SegmentContext&, int);
    void generate_induce_read(std::string fragment,const std::string& adapter,int thread);
    void get_read_quality(std::vector<short>&, int, int);
    void add_baseCall_error(std::vector<short>&, int);
    // Fragment distribution is a cumulative weight vector prepared by the caller.
    static bool generate_paired_reads_with_indel(const radiseq::SegmentContext&, ART&, ART&, int, const std::vector<double>&, int);
    const std::string* get_final_read_sequence(int);
};
#endif
