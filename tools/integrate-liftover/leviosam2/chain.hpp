/*
 * chain.hpp
 *
 * Building a lift-over map from a chain file and performing lift-over
 *
 * Author: Nae-Chyun Chen
 * Dept. of Computer Science, Johns Hopkins University
 *
 * Distributed under the MIT license
 * https://github.com/milkschen/leviosam2
 */
#ifndef CHAIN_HPP
#define CHAIN_HPP

#include <htslib/sam.h>

#include <iostream>
#include <queue>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <unordered_map>

namespace chain {
/* Chain interval object
 * Each interval is a gapless alignment between the source and the dest
 * references.
 */
class Interval {
   public:
    Interval(std::string t, int32_t so, int32_t se, int32_t o, bool ss);
    void debug_print_interval() const;

    std::string target;
    int32_t offset;
    int32_t source_start, source_end;
    bool strand;  // true: "+"; false: "-"
};

using IntervalMap = std::unordered_map<std::string, std::vector<Interval>>;
using LengthMap = std::vector<std::pair<std::string, int32_t>>;

class ChainMap {
   public:
    ChainMap(const std::string &text, int verbose, int allowed_intvl_gaps,
             const LengthMap &lm);
    int get_start_rank(const std::string &contig, int pos) const;
    bool lift_segment(bam1_t *aln, sam_hdr_t *hdr_source, sam_hdr_t *hdr_dest,
                      bool first_seg, std::string &dest_contig);

   private:
    void sort_interval_map();
    void sort_intervals(std::string contig);
    void debug_print_interval_map();
    void debug_print_intervals(std::string contig, const int n);
    bool interval_map_sanity_check();
    bool update_interval_indexes(const std::string &contig, const int32_t pos,
                                 int32_t &sidx, int32_t &eidx);

    std::string lift_contig(const Interval &intvl);
    int lift_cigar(const std::string &contig, bam1_t *aln,
                   const int &start_sidx, const int &end_sidx,
                   int num_sclip_start, int num_sclip_end);
    std::vector<uint32_t> lift_cigar_core(const std::string &contig,
                                          bam1_t *aln, const int &start_sidx,
                                          const int &end_sidx,
                                          const int &num_sclip_start,
                                          const int &num_sclip_end);
    void lift_cigar_core_one_run(
        std::vector<uint32_t> &new_cigar,
        std::queue<std::tuple<int32_t, int32_t>> &break_points,
        uint32_t cigar_op_len, unsigned int cigar_op, const uint32_t qlen,
        int &tmp_gap, int &query_offset);

    hts_pos_t lift_pos(const hts_pos_t &pos, const Interval &intvl);
    int32_t get_num_clipped(const int32_t pos, const bool leftmost,
                            const std::string &contig, int32_t &sidx,
                            const int32_t &eidx);

    void parse_chain_line(std::string line, std::string &source,
                          std::string &target,
                          int32_t &source_offset, int32_t &target_offset,
                          bool &strand, const LengthMap &length_map);

    // Checks the gap size between the intervals overlapped with an alignment.
    bool check_multi_intvl_legality(const std::string &source_contig,
                                    const std::string &read_name,
                                    const int &start_idx, const int &end_idx,
                                    const int &allowed_intvl_gaps);

    const int verbose;
    const int allowed_intvl_gaps;
    IntervalMap interval_map;

    std::queue<std::tuple<int32_t, int32_t>> get_bp(const std::string &contig,
                                                    const bam1_core_t *const c,
                                                    const int &start_sidx,
                                                    const int &end_sidx);

    void validate_chain_target_chromosome(const std::string &target,
                                          const int32_t &target_len,
                                          const LengthMap &length_map);

    // Debug functions
    void debug_print_interval_queries(const bool first_seg, const bool leftmost,
                                      const std::string contig,
                                      const int32_t pos, const int32_t sidx,
                                      const int32_t eidx);
};

}  // namespace chain

#endif
