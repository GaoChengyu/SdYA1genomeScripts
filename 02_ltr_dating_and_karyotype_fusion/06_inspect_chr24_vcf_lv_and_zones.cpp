/*
==============================================================================
Program 06: Stratification of chr24 VCF Calls by Bubble Level (LV) & Junction Zone
==============================================================================
Purpose:
  Partitions all chr24 VCF records across the four structural segments
  (0-34.78 Mb collinear core, 34.78-38.90 Mb 4.12-Mb deletion gap, 38.90-39.35 Mb
  44-kb micro-island, and 39.35-41.15 Mb telomeric 1.80-Mb gap) and bubble
  nesting levels (LV = 0 to >= 3), confirming complete absence of 65,262 gap
  sites across all six fused haplotypes.

Manuscript Mapping:
  Results Section 2 and Table S2.

Compilation:
  c++ -O2 -std=c++17 06_inspect_chr24_vcf_lv_and_zones.cpp -lz -o inspect_chr24_vcf_lv_and_zones

Usage:
  ./inspect_chr24_vcf_lv_and_zones <sdavPan.full.vcf.gz> <out_dir>
==============================================================================
*/

#include <zlib.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

inline int parse_gt(const char* s, const char* e) {
    if (s >= e || *s == '.') return -1;
    int v = 0;
    while (s < e && *s >= '0' && *s <= '9') { v = v * 10 + (*s - '0'); ++s; }
    return v;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <sdavPan.full.vcf.gz> <out_dir>\n";
        return 1;
    }
    const std::string vcf_path = argv[1];
    const std::string out_dir = argv[2];

    gzFile gz = gzopen(vcf_path.c_str(), "rb");
    gzbuffer(gz, 4 * 1024 * 1024);

    // Inspect chr24 VCF across ALL LV values (0, 1, 2, >=3) and 4 chr24 segments:
    // seg 0: 0 - 34.78 Mb (collinear chr24)
    // seg 1: 34.78 - 38.90 Mb (fusion 4.1Mb gap!)
    // seg 2: 38.90 - 39.35 Mb (44kb micro-island)
    // seg 3: 39.35 - 41.15 Mb (distal telomeric 1.8Mb)
    struct SegStat {
        int64_t lv_cnt[4] = {0, 0, 0, 0};
        int64_t n_rec = 0, n_sv_ge50 = 0;
        int64_t hap_called[15] = {0};
        int64_t sd_AB_c = 0, sd_AB_d = 0, sd25_34_c = 0, sd25_34_d = 0, sc_12_c = 0, sc_12_d = 0, sn_CD_c = 0, sn_CD_d = 0;
    };
    SegStat stats[4];

    std::string line;
    const size_t BUFSZ = 1024 * 1024;
    std::vector<char> buf(BUFSZ);
    line.reserve(256 * 1024);

    auto proc = [&](const std::string& l) {
        if (l.empty() || l[0] == '#') return;
        size_t t0 = l.find('\t');
        if (t0 != 5 || l.compare(0, 5, "chr24") != 0) return;

        const char* p = l.c_str();
        const char* ep = p + l.size();
        const char* cols[26];
        int ncol = 0;
        cols[ncol++] = p;
        for (const char* q = p; q < ep && ncol < 26; ++q) {
            if (*q == '\t') cols[ncol++] = q + 1;
        }
        if (ncol < 25) return;

        int64_t pos = 0;
        for (const char* q = cols[1]; *q != '\t'; ++q) pos = pos * 10 + (*q - '0');
        int seg = (pos < 34780000) ? 0 : (pos < 38900000 ? 1 : (pos < 39350000 ? 2 : 3));
        SegStat& st = stats[seg];
        st.n_rec++;

        int ref_len = static_cast<int>((cols[4] - 1) - cols[3]);
        int max_alt_len = 0, cur_len = 0;
        for (const char* q = cols[4]; *q != '\t'; ++q) {
            if (*q == ',') { max_alt_len = std::max(max_alt_len, cur_len); cur_len = 0; }
            else ++cur_len;
        }
        max_alt_len = std::max(max_alt_len, cur_len);
        if (std::abs(max_alt_len - ref_len) >= 50) st.n_sv_ge50++;

        int lv = 0;
        const char* info_s = cols[7], *info_e = cols[8] - 1;
        for (const char* q = info_s; q + 3 <= info_e; ++q) {
            if ((q == info_s || *(q - 1) == ';') && q[0] == 'L' && q[1] == 'V' && q[2] == '=') {
                lv = 0;
                for (const char* r = q + 3; r < info_e && *r >= '0' && *r <= '9'; ++r) lv = lv * 10 + (*r - '0');
                break;
            }
        }
        st.lv_cnt[std::min(3, lv)]++;

        int gt[15];
        for (int h = 0; h < 15; ++h) {
            const char* gs = cols[9 + h];
            const char* ge = (9 + h + 1 < ncol) ? (cols[10 + h] - 1) : ep;
            const char* cs = static_cast<const char*>(memchr(gs, ':', ge - gs));
            if (cs) ge = cs;
            gt[h] = parse_gt(gs, ge);
            if (gt[h] >= 0) st.hap_called[h]++;
        }
        if (gt[8] >= 0) { st.sd_AB_c++; if (gt[8] != 0) st.sd_AB_d++; }
        if (gt[6] >= 0 && gt[7] >= 0) { st.sd25_34_c++; if (gt[6] != gt[7]) st.sd25_34_d++; }
        if (gt[0] >= 0 && gt[1] >= 0) { st.sc_12_c++; if (gt[0] != gt[1]) st.sc_12_d++; }
        if (gt[13] >= 0 && gt[14] >= 0) { st.sn_CD_c++; if (gt[13] != gt[14]) st.sn_CD_d++; }
    };

    while (true) {
        int nr = gzread(gz, buf.data(), BUFSZ);
        if (nr <= 0) break;
        const char* cur = buf.data(), *end = cur + nr;
        while (cur < end) {
            const char* nl = static_cast<const char*>(memchr(cur, '\n', end - cur));
            if (nl) { line.append(cur, nl - cur); proc(line); line.clear(); cur = nl + 1; }
            else { line.append(cur, end - cur); break; }
        }
    }
    if (!line.empty()) proc(line);
    gzclose(gz);

    const char* sname[4] = {"0_34.78Mb_collinear", "34.78_38.90Mb_gap", "38.90_39.35Mb_island", "39.35_41.15Mb_telomere"};
    std::ofstream fout(out_dir + "/chr24_vcf_all_lv_segments.tsv");
    fout << "segment\tn_rec\tlv0\tlv1\tlv2\tlv3plus\tn_sv_ge50\t"
         << "call_Sc1\tcall_Sc2\tcall_Sc3\tcall_Sc4\t"
         << "call_Sd25_1\tcall_Sd25_2\tcall_Sd25_3\tcall_Sd25_4\t"
         << "call_SdB\tcall_SdC\tcall_SdD\t"
         << "call_SnA\tcall_SnB\tcall_SnC\tcall_SnD\t"
         << "pct_diff_SdAB\tpct_diff_Sd25_34\tpct_diff_Sc12\tpct_diff_SnCD\n";
    auto pct = [](int64_t c, int64_t d) { return c > 0 ? (100.0 * d / c) : -1.0; };
    for (int s = 0; s < 4; ++s) {
        const auto& st = stats[s];
        fout << sname[s] << "\t" << st.n_rec << "\t" << st.lv_cnt[0] << "\t" << st.lv_cnt[1] << "\t" << st.lv_cnt[2] << "\t" << st.lv_cnt[3] << "\t" << st.n_sv_ge50;
        for (int h = 0; h < 15; ++h) fout << "\t" << st.hap_called[h];
        fout << std::fixed << std::setprecision(2)
             << "\t" << pct(st.sd_AB_c, st.sd_AB_d)
             << "\t" << pct(st.sd25_34_c, st.sd25_34_d)
             << "\t" << pct(st.sc_12_c, st.sc_12_d)
             << "\t" << pct(st.sn_CD_c, st.sn_CD_d) << "\n";
    }
    std::cerr << "Done all-LV chr24 VCF segment audit!\n";
    return 0;
}
