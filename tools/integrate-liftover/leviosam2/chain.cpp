/*
 * chain.cpp
 *
 * Building a lift-over map from a chain file and performing lift-over
 *
 * Author: Nae-Chyun Chen
 * Dept. of Computer Science, Johns Hopkins University
 *
 * Distributed under the MIT license
 * https://github.com/milkschen/leviosam2
 */
#include "chain.hpp"
#include "cigar.hpp"

#include <algorithm>
#include <cmath>
#include <regex>
#include <sstream>
#include <stdexcept>

#define VERBOSE_INFO 1
#define VERBOSE_DEBUG 2
#define VERBOSE_DEV 3

namespace chain {
Interval::Interval(std::string t, int32_t so, int32_t se, int32_t o, bool ss) {
    target = t;
    offset = o;
    source_start = so;
    source_end = se;
    strand = ss;
}

void Interval::debug_print_interval() const {
    std::string ss = (strand) ? "+" : "-";
    std::cerr << "[" << source_start << ":" << source_end << ")->" << target
              << " (" << ss << "); offset = " << offset << "\n";
}

ChainMap::ChainMap(const std::string &text, int verbose, int allowed_intvl_gaps,
                   const LengthMap &lm)
    : verbose(verbose), allowed_intvl_gaps(allowed_intvl_gaps) {
    std::istringstream chain_f(text);
    std::string line, source, target;
    int32_t source_offset = 0, target_offset = 0;
    bool current_ss = true;
    while (getline(chain_f, line)) {
        parse_chain_line(line, source, target, source_offset,
                         target_offset, current_ss, lm);
    }
    if (verbose > 2) {
        debug_print_interval_map();
        std::cerr << "\n\nsort intervals\n\n";
    }
    sort_interval_map();
    if (verbose > 2) {
        debug_print_interval_map();
    }
    if (!interval_map_sanity_check()) throw std::runtime_error("overlapping intervals");
}

void ChainMap::sort_interval_map() {
    for (auto &itr : interval_map) {
        sort_intervals(itr.first);
    }
}

/* Sort the intervals in a ChainMap in ascending order */
void ChainMap::sort_intervals(std::string contig) {
    std::sort(interval_map[contig].begin(), interval_map[contig].end(),
              [](const Interval &lhs, const Interval &rhs) {
                  return lhs.source_start < rhs.source_start;
              });
}

void ChainMap::debug_print_interval_map() {
    for (auto &intvl_map : interval_map) {
        debug_print_intervals(intvl_map.first, -1);
    }
}

/** Prints the intervals in a ChainMap.
 *
 * @param contig Contig name.
 */
void ChainMap::debug_print_intervals(std::string contig, const int n) {
    int cnt = 0;
    for (auto &intvl : interval_map[contig]) {
        cnt += 1;
        intvl.debug_print_interval();
        if (n > 0 && cnt >= n) {
            std::cerr << "\n";
            return;
        }
    }
    std::cerr << "\n";
}

/* Check if the interval map contains any overlaps in the source reference
 * Logic: for each interval, its ending position <= next starting position
 *
 * Return true if pass; false otherwise.
 */
bool ChainMap::interval_map_sanity_check() {
    for (auto &itr : interval_map) {
        const auto &v = itr.second;
        for (size_t i = 0; i + 1 < v.size(); i++) {
            if (v[i].source_end > v[i + 1].source_start) {
                std::cerr << "[E::chain::interval_map_sanity_check]  "
                          << itr.first << "\n";
                v[i].debug_print_interval();
                v[i + 1].debug_print_interval();
                return false;
            }
        }
    }
    return true;
}

// checked_chain() допускает один или два блока, покрывающих весь источник.
// Как в LevioSAM2 0.5.0, rank считает разные метки строго левее pos.
// Для соседних блоков метки могут совпасть, тогда учитываем их один раз.
static int boundary_rank(const std::vector<Interval> &blocks, int pos, bool start) {
    int rank = 0, previous = -1;
    const int last = blocks.back().source_end - 1;
    for (const auto &block : blocks) {
        int marker = start ? std::max(0, block.source_start - 1)
                           : std::min(last, block.source_end);
        if (marker >= pos) break;
        if (marker != previous) ++rank;
        previous = marker;
    }
    return rank;
}

int ChainMap::get_start_rank(const std::string &contig, int pos) const {
    auto it = interval_map.find(contig);
    if (pos < 0 || it == interval_map.end()) return -1;
    const auto &blocks = it->second;
    return boundary_rank(blocks, std::min(pos, blocks.back().source_end - 1), true);
}

bool ChainMap::update_interval_indexes(const std::string &contig, int32_t pos,
                                       int32_t &sidx, int32_t &eidx) {
    auto it = interval_map.find(contig);
    if (it == interval_map.end() || pos < 0 || pos >= it->second.back().source_end)
        return false;
    const auto &blocks = it->second;
    sidx = boundary_rank(blocks, pos, true) - 1;
    eidx = std::max(0, boundary_rank(blocks, pos, false) - 1);
    return sidx >= 0;
}

/**
 * Checks the target length against the minimap2 index.
 *
 * @param target target chromosome name
 * @param target_len target chromosome length from the chain record
 * @param length_map length map from minimap2
 */
void ChainMap::validate_chain_target_chromosome(const std::string &target,
                                                const int32_t &target_len,
                                                const LengthMap &length_map) {
    for (auto &x : length_map) {
        if (x.first == target && x.second != target_len) {
            std::cerr << "[E::chain::parse_chain_line] Mismatched "
                         "target chromosome length between the fasta "
                         "index (-F) and the chain file (-c). One "
                         "potential fix is to invert the target and "
                         "query chains in the input chain file (-c). "
                         "Note that levioSAM2 uses the \"target\" "
                         "chain as the source genome and the \"query\" "
                         "chain as the destination genome. \n";
            std::cerr << "target chromosome: " << target << "\n";
            std::cerr << "target length (chain file): " << target_len << "\n";
            std::cerr << "target length (fasta.fai file): " << x.second << "\n";
            throw std::runtime_error("invalid chain");
        }
    }
}

/* Parse a chain line and update the ChainMap
 */
void ChainMap::parse_chain_line(std::string line, std::string &source,
                                std::string &target,
                                int32_t &source_offset, int32_t &target_offset,
                                bool &strand, const LengthMap &length_map) {
    std::regex s_re("\\s+");  // space
    std::vector<std::string> vec(
        std::sregex_token_iterator(line.begin(), line.end(), s_re, -1),
        std::sregex_token_iterator());

    try {
        if (vec[0] == "chain") {
            if (vec.size() != 13) {
                std::cerr
                    << "[E::chain::parse_chain_line] Error during parsing chain"
                    << line << "\n";
                std::cerr << "Invalid chain header\n";
                throw std::runtime_error("invalid chain");
            }
            source = vec[2];
            target = vec[7];
            int32_t target_len = stoi(vec[8]);
            strand = (vec[4] == vec[9]);
            source_offset = stoi(vec[5]);
            target_offset =
                (strand) ? stoi(vec[10]) : target_len - stoi(vec[10]);
            validate_chain_target_chromosome(target, target_len, length_map);
        } else if (vec[0] != "") {
            int32_t s_int_start = source_offset;
            int32_t t_int_start = target_offset;
            int32_t s = stoi(vec[0]);
            int32_t s_int_end = source_offset + s;
            int32_t t_int_end =
                (strand) ? target_offset + s : target_offset - s;

            if (verbose > 1)
                fprintf(stderr, "source (%d-%d), target (%d-%d)\n", s_int_start,
                        s_int_end, t_int_start, t_int_end);
            int32_t offset =
                (strand) ? t_int_start - s_int_start : t_int_end - s_int_start;
            Interval intvl(target, s_int_start, s_int_end, offset, strand);
            if (verbose > 1) intvl.debug_print_interval();

            interval_map[source].push_back(intvl);

            if (vec.size() == 3) {
                // Update offsets contributed by the variant
                source_offset = s_int_end + stoi(vec[1]);
                if (strand) {
                    target_offset = t_int_end + stoi(vec[2]);
                } else {
                    target_offset = t_int_end - stoi(vec[2]);
                }
            }
        } else {
            source = "";
            target = "";
            source_offset = 0;
            target_offset = 0;
            strand = true;
        }
    } catch (...) {
        std::cerr
            << "[E::chain::parse_chain_line] Error during parsing chain:\n"
            << line << "\n";
        throw std::runtime_error("invalid chain");
    }

    if (verbose > 1) {
        for (auto &&s : vec) std::cerr << s << " ";
        std::cerr << "\n";
    }
}

/* Lift CIGAR
 * A fast version of `lift_cigar()`, which is used when auxiliary information
 * including query start/end interval ranks and #clipped bases is available.
 *
 * The CIGAR string is updated in two cases:
 *   (1) the start-/end-ing position of the segment is outside of an interval,
 * where we set the overhangs as soft clipped (2) the segment overlaps one or
 * more gaps between two valid intervals, where we update the CIGAR with INS or
 * DEL operators
 */
int ChainMap::lift_cigar(const std::string &contig, bam1_t *aln,
                         const int &start_sidx, const int &end_sidx,
                         int num_sclip_start, int num_sclip_end) {
    if (aln->core.l_qseq > 0 &&
        aln->core.l_qseq < (num_sclip_start + num_sclip_end)) {
        return -1;
    }
    uint32_t *cigar = bam_get_cigar(aln);

    // Replace `=`/`X` operators with `M`.
    // LevioSAM2 currently accepts reading CIGAR strings in the extended CIGAR
    // format, but only outputs in the traditional format, where both matches
    // and mismatches are represented using the `M` operator.
    bool extended_cigar = false;
    for (int i = 0; i < aln->core.n_cigar; i++) {
        auto cigar_op_len = bam_cigar_oplen(cigar[i]);
        auto cigar_op = bam_cigar_op(cigar[i]);
        if (cigar_op == BAM_CEQUAL || cigar_op == BAM_CDIFF) {
            cigar_op = BAM_CMATCH;
            extended_cigar = true;
        }
        cigar[i] = bam_cigar_gen(cigar_op_len, cigar_op);
    }

    // If the read sits perfectly inside an interval, just copy the
    // CIGAR (or reverse it if in an inversed region):
    //  - no sidx diff
    //  - neither sclip values are positive
    if ((num_sclip_start <= 0) && (num_sclip_end <= 0) &&
        (start_sidx == end_sidx)) {
        uint32_t *cigar = bam_get_cigar(aln);

        if (interval_map[contig][start_sidx].strand) {
            // If the input SAM uses the extended CIGAR format, we replace the
            // `=X` ops with `M`s and merge these `M` runs.
            if (extended_cigar) {
                std::vector<uint32_t> new_cigar;
                for (int i = 0; i < aln->core.n_cigar; i++) {
                    auto cigar_op_len = bam_cigar_oplen(cigar[i]);
                    auto cigar_op = bam_cigar_op(cigar[i]);
                    Cigar::push_cigar(new_cigar, cigar_op_len, cigar_op, false);
                }
                Cigar::update_cigar(aln, new_cigar);
            }
            return 0;
        } else if (!interval_map[contig][start_sidx].strand) {
            // reversed interval
            std::vector<uint32_t> new_cigar;
            if (extended_cigar) {
                for (int i = 0; i < aln->core.n_cigar; i++) {
                    auto cigar_op_len = bam_cigar_oplen(cigar[i]);
                    auto cigar_op = bam_cigar_op(cigar[i]);
                    Cigar::push_cigar(new_cigar, cigar_op_len, cigar_op, false);
                }
                std::reverse(new_cigar.begin(), new_cigar.end());
                Cigar::update_cigar(aln, new_cigar);
            } else {
                for (int i = 0; i < aln->core.n_cigar; i++)
                    new_cigar.push_back(cigar[i]);
                for (int i = 0; i < aln->core.n_cigar; i++)
                    *(cigar + i) = new_cigar[aln->core.n_cigar - i - 1];
            }
        }
        return 0;
    }

    std::vector<uint32_t> new_cigar = lift_cigar_core(
        contig, aln, start_sidx, end_sidx, num_sclip_start, num_sclip_end);

    Cigar::update_cigar(aln, new_cigar);

    // There must be >=1 M/I/D/N OPs in the CIGAR, otherwise it's not valid
    bool contain_midn = false;
    for (auto &cg : new_cigar) {
        if (bam_cigar_op(cg) == BAM_CMATCH || bam_cigar_op(cg) == BAM_CINS ||
            bam_cigar_op(cg) == BAM_CDEL || bam_cigar_op(cg) == BAM_CREF_SKIP) {
            contain_midn = true;
            break;
        }
    }
    if (!contain_midn) return -1;

    return 0;
}

/* Lift one CIGAR run
 */
void ChainMap::lift_cigar_core_one_run(
    std::vector<uint32_t> &new_cigar,
    std::queue<std::tuple<int32_t, int32_t>> &break_points,
    uint32_t cigar_op_len, unsigned int cigar_op, const uint32_t qlen,
    int &tmp_gap, int &query_offset) {
    int second_half_len = 0;
    // If CIGAR op doesn't consume QUERY, just copy it to `new_cigar`
    if (!(bam_cigar_type(cigar_op) & 1)) {
        Cigar::push_cigar(new_cigar, cigar_op_len, cigar_op, false);
    } else {
        // Resolve tmp gap bases when we encounter an "M" op
        if (tmp_gap > 0 && cigar_op == BAM_CMATCH) {
            if (tmp_gap < cigar_op_len) {
                cigar_op_len -= tmp_gap;
                tmp_gap = 0;
            } else {
                tmp_gap -= cigar_op_len;
                return;
            }
        }
        auto next_bp = break_points.empty() ? 0 : std::get<0>(break_points.front());
        auto next_q_offset = query_offset + cigar_op_len;
        if (verbose >= VERBOSE_DEV) {
            if (tmp_gap != 0) std::cerr << "  tmp_gap = " << tmp_gap << "\n";
            std::cerr << "  next_bp = " << next_bp
                      << ", next_q_offset = " << next_q_offset << "\n";
            std::cerr << "  original CIGAR = " << cigar_op_len
                      << bam_cigar_opchr(cigar_op) << "\n";
            if (next_q_offset <= next_bp)
                std::cerr << "  have not reach next_bp: " << cigar_op_len
                          << bam_cigar_opchr(cigar_op) << "\n";
        }
        // Push the current CIGAR OP and advance if have not reached the next
        // breakpoint or there are no remaining breakpoints
        if (next_q_offset <= next_bp || break_points.size() == 0) {
            Cigar::push_cigar(new_cigar, cigar_op_len, cigar_op, false);
            query_offset += cigar_op_len;
            // Split one CIGAR chunk into two parts and insert lift-over bases
            // there
        } else {
            second_half_len = cigar_op_len;
            while (next_q_offset > next_bp && next_bp >= query_offset) {
                auto first_half_len = next_bp - query_offset;
                if (first_half_len > 0) {
                    Cigar::push_cigar(new_cigar, first_half_len, cigar_op,
                                      false);
                    second_half_len -= first_half_len;
                    query_offset += first_half_len;
                }
                int32_t diff = std::get<1>(break_points.front());
                if (verbose >= VERBOSE_DEV) {
                    std::cerr << "  first half: " << first_half_len
                              << bam_cigar_opchr(cigar_op)
                              << " (query_offset -> " << query_offset << ")\n";
                    if (diff > 0)
                        std::cerr << "  update liftover CDEL: " << diff
                                  << bam_cigar_opchr(BAM_CDEL) << "\n";
                    else if (diff < 0)
                        std::cerr << "  update liftover CINS: " << -diff
                                  << bam_cigar_opchr(BAM_CINS) << "\n";
                }
                // `diff` could be zero when there's a postive-sized poorly
                // aligned chunk but that will not affect CIGAR updates
                //
                // Unmatched bases in the dest reference
                // (Dest has an insertion w.r.t. source)
                // E.g.
                // read:   TTTT----CCCCCCCGGGG
                // source: TTTT----CCCCCCCGGGG
                // dest:   TTTTAAAACCCCCCCGGGG
                // bp = 4, diff = 4
                // 15M -> 4M4D11M
                if (diff > 0) {  // D
                    Cigar::push_cigar(new_cigar, diff, BAM_CDEL, false);
                    // Unmatched bases in the source reference
                    // (Dest has an deletion w.r.t source)
                    // E.g.
                    // read:   TTTTAAAACCCCCCC
                    // source: TTTTAAAACCCCCCC
                    // dest:   TTTT----CCCCCCC
                    // bp = 4, diff = -4
                    // 15M -> 4M4I7M
                } else if (diff < 0) {  // I
                    // If updating `diff` bases makes the CIGAR longer than
                    // QUERY, truncate `diff` to fit the sequence length.
                    if (query_offset - diff > qlen) {
                        diff = query_offset - qlen;
                    }
                    Cigar::push_cigar(new_cigar, -diff, BAM_CINS, false);
                    if (cigar_op != BAM_CINS)
                        second_half_len += diff;
                    else
                        tmp_gap -= diff;
                    query_offset -= diff;
                }

                // Popping an empty queue results in undefined behaviors
                if (break_points.size() == 0) {
                    break;
                } else {
                    break_points.pop();
                    if (break_points.empty()) break;
                    next_bp = std::get<0>(break_points.front());
                }
            }
            if (second_half_len < 0) {
                // tmp_gap = -second_half_len;
                tmp_gap -= second_half_len;
            } else if (second_half_len > 0) {
                Cigar::push_cigar(new_cigar, second_half_len, cigar_op, false);
                query_offset += second_half_len;
            }
        }
    }

    if (verbose >= VERBOSE_DEBUG) {
        if (tmp_gap != 0) std::cerr << "  tmp_gap = " << tmp_gap << "\n";
        if (second_half_len > 0) {
            std::cerr << "  second_half: " << second_half_len
                      << bam_cigar_opchr(cigar_op) << "\n";
        }
        std::cerr << "  query_offset -> " << query_offset << "\n";
    }
}

/* Core CIGAR lifting function
 *
 * Return a pointer of uint32_t in the htslib CIGAR format.
 */
std::vector<uint32_t> ChainMap::lift_cigar_core(
    const std::string &contig, bam1_t *aln, const int &start_sidx,
    const int &end_sidx, const int &num_sclip_start, const int &num_sclip_end) {
    uint32_t *cigar = bam_get_cigar(aln);
    bam1_core_t *c = &(aln->core);

    // c->l_qseq is someimes zero, e.g secondary alignments
    // We can calculate the actual value by parsing its CIGAR
    uint32_t qlen =
        (c->l_qseq > 0) ? c->l_qseq : bam_cigar2qlen(aln->core.n_cigar, cigar);
    if (qlen == 0) {
        std::vector<uint32_t> new_cigar(cigar, cigar + c->n_cigar);
        return new_cigar;
    }

    if (verbose >= VERBOSE_DEBUG) {
        std::cerr << "  num_sclip_start = " << num_sclip_start << "\n";
        std::cerr << "  num_sclip_end = " << num_sclip_end << "\n";
        std::cerr << "    start " << start_sidx << ", pend " << end_sidx
                  << "\n";
        std::cerr << "  * old: ";
        for (int i = 0; i < aln->core.n_cigar; i++) {
            auto cigar_op_len = bam_cigar_oplen(cigar[i]);
            auto cigar_op = bam_cigar_op(cigar[i]);
            std::cerr << cigar_op_len << bam_cigar_opchr(cigar_op);
        }
        std::cerr << "\n  pos: " << c->pos << "\n";
    }

    auto break_points = get_bp(contig, c, start_sidx, end_sidx);

    std::vector<uint32_t> new_cigar;
    // Number of bases that need to be clipped in next iterations
    int query_offset = 0;
    int idx = 0;
    // The POS of a SAM record represents the first non-clipped base,
    // so we don't update the initial "S" run
    if (bam_cigar_op(cigar[0]) == BAM_CSOFT_CLIP) {
        idx += 1;
        auto cigar_op_len = bam_cigar_oplen(cigar[0]);
        Cigar::push_cigar(new_cigar, cigar_op_len, BAM_CSOFT_CLIP, false);
    }

    int tmp_gap = 0;
    // We first handle soft clipped bases
    if (num_sclip_start > 0) {
        Cigar::sclip_cigar_front(cigar, aln->core.n_cigar, num_sclip_start,
                                 new_cigar, idx, query_offset);
    }
    for (auto i = idx; i < aln->core.n_cigar; i++) {
        auto cigar_op_len = bam_cigar_oplen(cigar[i]);
        auto cigar_op = bam_cigar_op(cigar[i]);
        if (verbose >= VERBOSE_DEBUG) {
            std::cerr << "\nOP=" << bam_cigar_opchr(cigar[i])
                      << ", OP_LEN=" << cigar_op_len << "\n";
        }

        // Replace `=`/`X` operators with `M`.
        // LevioSAM2 currently accepts reading CIGAR strings in the extended
        // CIGAR format, but only outputs in the traditional format, where both
        // matches and mismatches are represented using the `M` operator. if
        // (cigar_op == BAM_CEQUAL || cigar_op == BAM_CDIFF)
        //     cigar_op = BAM_CMATCH;

        if (start_sidx == end_sidx) {
            // If within one interval, update CIGAR and jump to the next CIGAR
            // operator
            Cigar::push_cigar(new_cigar, cigar_op_len, cigar_op, false);
        } else {
            // Lift one cigar run
            lift_cigar_core_one_run(new_cigar, break_points, cigar_op_len,
                                    cigar_op, qlen, tmp_gap, query_offset);
        }
    }

    // If there are "borrowed" bases (added during liftover) not yet
    // returned, we need to truncate them from the end to make sure
    // CIGAR is valid (bam_cigar2qlen == l_qseq)
    if (tmp_gap > 0) {
        Cigar::pop_cigar(new_cigar, tmp_gap);
    }

    // Clip from back
    if (num_sclip_end > 0) {
        Cigar::sclip_cigar_back(new_cigar, num_sclip_end);
    }

    // If there's an "I" in the front or back, replace it with "S"
    if (new_cigar.empty()) return new_cigar;
    if (bam_cigar_op(new_cigar[0]) == BAM_CINS) {
        auto l = bam_cigar_oplen(new_cigar[0]);
        new_cigar[0] = bam_cigar_gen(l, BAM_CSOFT_CLIP);
    }
    if (bam_cigar_op(new_cigar.back()) == BAM_CINS) {
        auto l = bam_cigar_oplen(new_cigar.back());
        new_cigar[new_cigar.size() - 1] = bam_cigar_gen(l, BAM_CSOFT_CLIP);
    }

    // Reverse CIGAR
    if (!interval_map[contig][start_sidx].strand) {
        std::reverse(new_cigar.begin(), new_cigar.end());
    }

    if (verbose >= VERBOSE_DEBUG) {
        std::cerr << "  len(new_cigar) = " << new_cigar.size() << "\n";
        Cigar::debug_print_cigar(&new_cigar[0], new_cigar.size());
    }
    return new_cigar;
}

/* Calculate the distance between a position and nearby chain intervals
 *
 * Return:
 *  - -1 if the query is invalid
 *  - 0 if the position is within a chain interval
 *  - a positive number if there's a positive distance between the position and
 * nearby intervals
 */
int32_t ChainMap::get_num_clipped(const int32_t pos, const bool leftmost,
                                  const std::string &contig, int32_t &sidx,
                                  const int32_t &eidx) {
    if ((sidx <= -1) || (eidx <= -1) || (sidx < eidx)) {
        return -1;
        // Special case: `sidx == 0 && eidx == 0` -> first interval for a contig
        // We can treat this as the `sidx>eidx` case
    } else if (sidx == eidx && eidx != 0) {
        int32_t num_clipped = 0;
        // Advance sidx if we are checking the starting pos of a query
        // Keep sidx unchanged if we are checking the ending pos
        if (leftmost) {
            // If pos is at the left of the rightmost interval, it's not valid
            if (sidx >= interval_map[contig].size() - 1) {
                return -1;
            }
            std::string t = interval_map[contig][sidx].target;
            auto next_intvl = interval_map[contig][sidx + 1];
            num_clipped = std::abs(pos - next_intvl.source_start);
            // For a reversed interval, source_start is open
            if (!next_intvl.strand) num_clipped += 1;
            sidx += 1;
            // Check if target references are the same
            if (next_intvl.target != t) {
                if (verbose >= VERBOSE_INFO)
                    std::cerr << "[I::chain::get_num_clipped] Mismatched "
                                 "target contig: "
                              << t << " and "
                              << interval_map[contig][sidx].target << "\n";
                return -1;
            }
        } else {
            auto curr_intvl = interval_map[contig][sidx];
            num_clipped = std::abs(pos - curr_intvl.source_end);
            // For a forward interval, source_end is open
            if (curr_intvl.strand) num_clipped += 1;
        }
        return num_clipped;
    } else if (sidx > eidx || (sidx == eidx && eidx == 0)) {
        std::string t = interval_map[contig][eidx].target;
        for (int i = eidx + 1; i <= sidx; i++) {
            if (interval_map[contig][i].target != t) {
                if (verbose >= VERBOSE_INFO)
                    std::cerr << "[I::chain::get_num_clipped] Mismatched "
                                 "target contig: "
                              << interval_map[contig][sidx].target << " and "
                              << interval_map[contig][eidx].target << "\n";
                return -1;
            }
        }
        return 0;
    }
    std::cerr << "[W::chain::get_num_clipped] Set to unmapped due to an "
                 "unexpected behavior.\n";
    return -1;
}

/**
 * Lifts an alignment segment (a paired-end read has two segments).
 *
 * @param aln Alignment object to be lifted.
 * @param hdr_source Source BAM header.
 * @param hdr_dest Target BAM header.
 * @param first_seg The minimap2 adapter projects each segment independently.
 * @param dest_contig Target reference contig.
 * @return True if liftable.
 */
bool ChainMap::lift_segment(bam1_t *aln, sam_hdr_t *hdr_source,
                            sam_hdr_t *hdr_dest, bool first_seg,
                            std::string &dest_contig) {
    bam1_core_t *c = &(aln->core);
    if (!first_seg || (c->flag & BAM_FUNMAP) || c->tid < 0) return false;
    if (verbose >= VERBOSE_DEBUG) {
        std::cerr << "\n[D::chain::lift_segment] " << bam_get_qname(aln)
                  << "\n";
    }

    int start_sidx = 0;
    int start_eidx = 0;
    auto pos = c->pos;
    std::string source_contig = hdr_source->target_name[c->tid];
    // Update start intervals; if any of the indexes is not valid,
    // the segment is unliftable
    if (!update_interval_indexes(source_contig, pos, start_sidx, start_eidx))
        return false;

    // sidx might be advanced here
    int32_t num_sclip_start =
        get_num_clipped(pos, true, source_contig, start_sidx, start_eidx);
    if (verbose >= VERBOSE_DEBUG) {
        debug_print_interval_queries(first_seg, true, source_contig, pos,
                                     start_sidx, start_eidx);
    }
    if (num_sclip_start < 0) {
        if (verbose >= VERBOSE_INFO) {
            std::cerr << "[I::chain::lift_segment] Set " << bam_get_qname(aln)
                      << " to unmapped -- invalid num_sclip_start\n";
        }
        return false;
    } else if (num_sclip_start > allowed_intvl_gaps) {
        if (verbose >= VERBOSE_INFO) {
            std::cerr << "[I::chain::lift_segment] Set " << bam_get_qname(aln)
                      << " to unmapped -- num_sclip_start > "
                      << allowed_intvl_gaps << "\n";
        }
        return false;
    }

    // Lift contig
    auto start_sintvl = interval_map[source_contig][start_sidx];
    if (!start_sintvl.strand) return false;  // checked_chain accepts +/+ only.
    dest_contig = ChainMap::lift_contig(start_sintvl);
    c->tid = sam_hdr_name2tid(hdr_dest, dest_contig.c_str());
    if (c->tid < 0) return false;

    auto pos_end = c->pos + bam_cigar2rlen(c->n_cigar, bam_get_cigar(aln));

    int end_sidx = 0;
    int end_eidx = 0;
    // Update end indexes; if either is unavailable, mark the segment as
    // unliftable
    if (!update_interval_indexes(source_contig, pos_end, end_sidx, end_eidx)) {
        return false;
    }
    if (verbose >= VERBOSE_DEBUG) {
        debug_print_interval_queries(first_seg, false, source_contig, pos_end,
                                     end_sidx, end_eidx);
    }

    int num_sclip_end =
        get_num_clipped(pos_end, false, source_contig, end_sidx, end_eidx);
    if (num_sclip_end < 0 || num_sclip_start + num_sclip_end > allowed_intvl_gaps)
        return false;

    // If the corresponding intervals of the left and right ends differ,
    // check if the intervals are legal.
    // Intervals with too large gap, inconsistent target/strandness will
    // not pass the check.
    if (start_sidx != end_sidx) {
        // Returns true if legal
        if (!check_multi_intvl_legality(source_contig, bam_get_qname(aln),
                                        start_sidx, end_sidx,
                                        allowed_intvl_gaps)) {
            return false;
        }
    }

    // Lift CIGAR before changing the original position.
    if (lift_cigar(source_contig, aln, start_sidx, end_sidx,
                   num_sclip_start, num_sclip_end) != 0) {
        if (verbose >= VERBOSE_INFO) {
            std::cerr << "[I::chain::lift_segment] Set " << bam_get_qname(aln)
                      << " to unmapped b/c of failure in lift_cigar\n";
        }
        return false;
    }

    if (!(c->flag & BAM_FUNMAP) && !(c->flag & BAM_FSECONDARY) &&
        !(c->flag & BAM_FSUPPLEMENTARY)) {
        uint32_t *cigar = bam_get_cigar(aln);
        if (c->l_qseq != bam_cigar2qlen(aln->core.n_cigar, cigar)) {
            std::cerr << "[W::chain::lift_segment] Read " << bam_get_qname(aln)
                      << " (flag=" << c->flag << " has mismatched c->l_qseq ("
                      << c->l_qseq << ") and bam_cigar2qlen ("
                      << bam_cigar2qlen(aln->core.n_cigar, cigar)
                      << "). This is not an expected behavior\n";
            Cigar::debug_print_cigar(cigar, c->n_cigar);
            return false;
        }
    }

    c->pos = lift_pos(c->pos, start_sintvl) + num_sclip_start;
    if (c->pos < 0) {
        std::cerr << "[W::chain::lift_segment] Read " << bam_get_qname(aln)
                  << " is lifted to a negative position (" << c->pos
                  << "). Set it to unmapped\n";
        if (verbose >= VERBOSE_DEBUG) {
            std::cerr << "flag=" << c->flag
                      << "; num_sclip_start=" << num_sclip_start
                      << ", num_sclip_end=" << num_sclip_end << "\n";
            Cigar::debug_print_cigar(bam_get_cigar(aln), c->n_cigar);
        }
        c->pos = 0;
        return false;
    }
    return true;
}

hts_pos_t ChainMap::lift_pos(const hts_pos_t &pos,
                             const chain::Interval &intvl) {
    if (intvl.strand) {
        return pos + intvl.offset;
    } else {
        return -pos + intvl.offset + intvl.source_start + intvl.source_end;
    }
}

std::string ChainMap::lift_contig(const chain::Interval &intvl) {
    return intvl.target;
}

std::queue<std::tuple<int32_t, int32_t>> ChainMap::get_bp(
    const std::string &contig, const bam1_core_t *const c,
    const int &start_sidx, const int &end_sidx) {
    std::queue<std::tuple<int32_t, int32_t>> break_points;
    for (auto i = start_sidx; i < end_sidx; i++) {
        int bp = interval_map[contig][i].source_end - c->pos;
        int diff;
        // forward strand
        // diff = -1 * (
        //   ( source_{start}(1) - source_{end}(0) ) -
        //   ( target_{start}(1) - target_{end}(0) ) )
        // = -1 * (
        //   ( source_{start}(1) - source_{end}(0) ) -
        //   ( source_{start}(1) + offset(1) - source_{end}(0) - offset(0) )
        // = offset(1) - offset(0)
        //
        // reversed strand
        // diff = -1 * (
        //   ( source_{start}(1) - source_{end}(0) ) -
        //   ( target_{start}(0) - target_{end}(1) ) )
        // = -1 * (
        //   ( source_{start}(1) - source_{end}(0) ) -
        //   ( source_{start}(0) + offset(0) - source_{end}(1) - offset(1) ) )
        // = ( offset(0) + source_{start}(0) + source_{end}(0) ) -
        //   ( offset(1) + source_{start}(1) + source_{end}(1) )
        if (interval_map[contig][i].strand) {  // forward
            diff = interval_map[contig][i + 1].offset -
                   interval_map[contig][i].offset;
        } else {  // reverse
            diff = (interval_map[contig][i].offset +
                    interval_map[contig][i].source_start +
                    interval_map[contig][i].source_end) -
                   (interval_map[contig][i + 1].offset +
                    interval_map[contig][i + 1].source_start +
                    interval_map[contig][i + 1].source_end);
        }
        if (interval_map[contig][i + 1].target !=
            interval_map[contig][i].target)
            continue;
        if (bp > 0) {
            break_points.push(std::make_tuple(bp, diff));
            if (verbose >= VERBOSE_DEBUG) {
                interval_map[contig][i].debug_print_interval();
                std::cerr << "bp=" << bp << ", diff=" << diff << "\n";
            }
        }
    }
    return break_points;
}

/**
 * Checks the gap size between the intervals overlapped with an alignment.
 *
 * If an alignment is overlapped with multiple intervals, check the gap size
 * between the intervals. If either (1) the offset difference between any
 * adjacent interval pair (2) the total offset difference between the first and
 * the last interval is greater than `allowed_intvl_gaps`, mark the alignment as
 * unliftable (return false).
 *
 * @param source_contig Source contig name.
 * @param read_name Read query name.
 * @param start_idx Interval index of the read starting position.
 * @param end_idx Interval index of the read ending position.
 * @param allowed_intvl_gaps Allowed number of gaps between the given range of
 * intervals.
 * @return True if liftable; false if not.
 */
bool ChainMap::check_multi_intvl_legality(const std::string &source_contig,
                                          const std::string &read_name,
                                          const int &start_idx,
                                          const int &end_idx,
                                          const int &allowed_intvl_gaps) {
    Interval start_sintvl = interval_map[source_contig][start_idx];
    Interval next_sintvl = interval_map[source_contig][end_idx];
    if (verbose >= VERBOSE_DEBUG) {
        std::cerr << "[D::chain::check_multi_intvl_legality] start_sintvl: ";
        start_sintvl.debug_print_interval();
        std::cerr << "[D::chain::check_multi_intvl_legality] next_sintvl: ";
        next_sintvl.debug_print_interval();
    }
    // Check the gap between the first and the last intervals
    int chain_gap = std::abs(next_sintvl.offset - start_sintvl.offset);
    if (chain_gap > allowed_intvl_gaps) {
        if (verbose >= VERBOSE_INFO) {
            std::cerr
                << "[I::chain::check_multi_intvl_legality] Set `" << read_name
                << "` to unmapped. The gap between the 1st and the last "
                   "chain segment is `"
                << chain_gap
                << "` and it is greater than the allowed_intvl_gaps value `"
                << allowed_intvl_gaps << "`\n";
        }
        return false;
    }
    // Check all interval pairs
    for (auto j = start_idx; j < end_idx; j++) {
        if (interval_map[source_contig][j].strand !=
            interval_map[source_contig][j + 1].strand) {
            if (verbose >= VERBOSE_INFO) {
                std::cerr << "[I::chain::check_multi_intvl_legality] Set "
                          << read_name
                          << " to unmapped -- intervals not having concordant "
                             "strandness\n";
            }
            return false;
        }
        if (interval_map[source_contig][j].target !=
            interval_map[source_contig][j + 1].target) {
            if (verbose >= VERBOSE_INFO) {
                std::cerr << "[I::chain::check_multi_intvl_legality] Set `"
                          << read_name
                          << "` to unmapped -- intervals not having concordant "
                             "targets\n";
            }
            return false;
        }
        if (std::abs(interval_map[source_contig][j + 1].offset -
                     interval_map[source_contig][j].offset) >
            allowed_intvl_gaps) {
            if (verbose >= VERBOSE_INFO) {
                std::cerr << "[I::chain::check_multi_intvl_legality] Set `"
                          << read_name << "` to unmapped -- >=1 chain gaps > "
                          << allowed_intvl_gaps << "\n";
            }
            return false;
        }
    }
    return true;
}

void ChainMap::debug_print_interval_queries(
    const bool first_seg, const bool leftmost, const std::string contig,
    const int32_t pos, const int32_t sidx, const int32_t eidx) {
    if (first_seg) {
        std::cerr << "First segment ";
        if (leftmost)
            std::cerr << "(start)\n";
        else
            std::cerr << "(estimated end)\n";
    } else {
        std::cerr << "Second segment";
        if (leftmost)
            std::cerr << "(start)\n";
        else
            std::cerr << "(estimated end)\n";
    }
    std::cerr << "  Source: " << contig << ":" << pos << "\n";
    std::cerr << "  Queried interval indexes:\n";
    std::cerr << "    start: " << sidx << " ";
    interval_map[contig][sidx].debug_print_interval();
    std::cerr << "    end  : " << eidx << " ";
    interval_map[contig][eidx].debug_print_interval();
}

}  // namespace chain
