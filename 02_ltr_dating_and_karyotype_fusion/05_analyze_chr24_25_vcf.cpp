/*
==============================================================================
Program 05: Per-100-kb VCF Variant Coverage and Pairwise Diversity on chr24/chr25
==============================================================================
Purpose:
  Scans sdavPan.full.vcf.gz across chr24 and chr25 in 100-kb windows to track
  per-haplotype genotyping callability, SNP/SV density, and within-individual
  pairwise heterozygosity across fused vs. unfused chromosome pairs.

Manuscript Mapping:
  Results Section 2, Fig. 2b, and Table S2.

Compilation:
  c++ -O2 -std=c++17 05_analyze_chr24_25_vcf.cpp -lz -o analyze_chr24_25_vcf

Usage:
  ./analyze_chr24_25_vcf <sdavPan.full.vcf.gz> <out_dir>
==============================================================================
*/

#include <zlib.h>
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

// Exact VCF columns in sdavPan.full.vcf.gz:
// 9..12:  Sc_Hap1..Sc_Hap4
// 13..16: Sd25_hap1..Sd25_hap4
// 17..19: Sd_hapB, Sd_hapC, Sd_hapD  (Sd_hapA is VCF reference = 0)
// 20..23: Sn_hapA..Sn_hapD
// 24:     _MINIGRAPH_
struct WinVCF {
    int n_records = 0;
    int n_lv0_snp = 0;
    int n_sv_ge50 = 0;
    int hap_cov[15] = {0}; // 0..3 Sc1..4, 4..7 Sd25_1..4, 8..10 Sd_B..D, 11..14 Sn_A..D
    int sd_AB_called = 0, sd_AB_diff = 0;
    int sd25_12_called = 0, sd25_12_diff = 0;
    int sd25_34_called = 0, sd25_34_diff = 0;
    int sd25_cross_called = 0, sd25_cross_diff = 0;
    int sc_12_called = 0, sc_12_diff = 0;
    int sc_34_called = 0, sc_34_diff = 0;
    int sc_cross_called = 0, sc_cross_diff = 0;
    int sn_AB_called = 0, sn_AB_diff = 0;
    int sn_CD_called = 0, sn_CD_diff = 0;
    int sn_cross_called = 0, sn_cross_diff = 0;
};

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

    std::vector<WinVCF> w24(415), w25(405);
    std::string line;
    const size_t BUFSZ = 1024 * 1024;
    std::vector<char> buf(BUFSZ);
    line.reserve(256 * 1024);

    auto proc = [&](const std::string& l) {
        if (l.empty() || l[0] == '#') return;
        size_t t0 = l.find('\t');
        if (t0 == std::string::npos) return;
        int chr_idx = -1;
        if (t0 == 5 && l.compare(0, 5, "chr24") == 0) chr_idx = 24;
        else if (t0 == 5 && l.compare(0, 5, "chr25") == 0) chr_idx = 25;
        else return;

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
        int b = static_cast<int>((pos - 1) / 100000);
        if (chr_idx == 24 && (b < 0 || b >= 415)) return;
        if (chr_idx == 25 && (b < 0 || b >= 405)) return;
        WinVCF& w = (chr_idx == 24) ? w24[b] : w25[b];
        w.n_records++;

        int ref_len = static_cast<int>((cols[4] - 1) - cols[3]);
        int max_alt_len = 0, cur_len = 0;
        bool is_biallelic = true;
        for (const char* q = cols[4]; *q != '\t'; ++q) {
            if (*q == ',') { is_biallelic = false; max_alt_len = std::max(max_alt_len, cur_len); cur_len = 0; }
            else ++cur_len;
        }
        max_alt_len = std::max(max_alt_len, cur_len);
        int sv_len = std::abs(max_alt_len - ref_len);

        const char* info_s = cols[7];
        const char* info_e = cols[8] - 1;
        bool is_lv0 = false;
        for (const char* q = info_s; q + 4 <= info_e; ++q) {
            if ((q == info_s || *(q - 1) == ';') && q[0] == 'L' && q[1] == 'V' && q[2] == '=' && q[3] == '0' &&
                (q + 4 == info_e || q[4] == ';')) {
                is_lv0 = true;
                break;
            }
        }
        if (!is_lv0) return;

        if (sv_len >= 50) w.n_sv_ge50++;
        if (!(is_biallelic && ref_len == 1 && max_alt_len == 1)) return;
        w.n_lv0_snp++;

        int gt[15];
        for (int h = 0; h < 15; ++h) {
            const char* gs = cols[9 + h];
            const char* ge = (9 + h + 1 < ncol) ? (cols[10 + h] - 1) : ep;
            const char* col_sep = static_cast<const char*>(memchr(gs, ':', ge - gs));
            if (col_sep) ge = col_sep;
            gt[h] = parse_gt(gs, ge);
            if (gt[h] >= 0) w.hap_cov[h]++;
        }
        // Sd_hapA (0) vs Sd_hapB (gt[8])
        if (gt[8] >= 0) { w.sd_AB_called++; if (gt[8] != 0) w.sd_AB_diff++; }
        // Sd25 hap1/2 (gt[4], gt[5]) vs hap3/4 (gt[6], gt[7])
        if (gt[4] >= 0 && gt[5] >= 0) { w.sd25_12_called++; if (gt[4] != gt[5]) w.sd25_12_diff++; }
        if (gt[6] >= 0 && gt[7] >= 0) { w.sd25_34_called++; if (gt[6] != gt[7]) w.sd25_34_diff++; }
        for (int a = 4; a < 6; ++a) for (int c = 6; c < 8; ++c) {
            if (gt[a] >= 0 && gt[c] >= 0) { w.sd25_cross_called++; if (gt[a] != gt[c]) w.sd25_cross_diff++; }
        }
        // Sc Hap1/2 (gt[0], gt[1]) vs Hap3/4 (gt[2], gt[3])
        if (gt[0] >= 0 && gt[1] >= 0) { w.sc_12_called++; if (gt[0] != gt[1]) w.sc_12_diff++; }
        if (gt[2] >= 0 && gt[3] >= 0) { w.sc_34_called++; if (gt[2] != gt[3]) w.sc_34_diff++; }
        for (int a = 0; a < 2; ++a) for (int c = 2; c < 4; ++c) {
            if (gt[a] >= 0 && gt[c] >= 0) { w.sc_cross_called++; if (gt[a] != gt[c]) w.sc_cross_diff++; }
        }
        // Sn hapA/B (gt[11], gt[12]) vs hapC/D (gt[13], gt[14])
        if (gt[11] >= 0 && gt[12] >= 0) { w.sn_AB_called++; if (gt[11] != gt[12]) w.sn_AB_diff++; }
        if (gt[13] >= 0 && gt[14] >= 0) { w.sn_CD_called++; if (gt[13] != gt[14]) w.sn_CD_diff++; }
        for (int a = 11; a < 13; ++a) for (int c = 13; c < 15; ++c) {
            if (gt[a] >= 0 && gt[c] >= 0) { w.sn_cross_called++; if (gt[a] != gt[c]) w.sn_cross_diff++; }
        }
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

    std::ofstream fout(out_dir + "/chr24_25_vcf_100kb_profile.tsv");
    fout << "contig\tbin_start\tn_records\tn_lv0_snp\tn_sv_ge50\t"
         << "call_Sc_h1\tcall_Sc_h2\tcall_Sc_h3\tcall_Sc_h4\t"
         << "call_Sd25_h1\tcall_Sd25_h2\tcall_Sd25_h3\tcall_Sd25_h4\t"
         << "call_Sd_hB\tcall_Sd_hC\tcall_Sd_hD\t"
         << "call_Sn_hA\tcall_Sn_hB\tcall_Sn_hC\tcall_Sn_hD\t"
         << "pct_Sd_AB\tpct_Sd25_12\tpct_Sd25_34\tpct_Sd25_cross\t"
         << "pct_Sc_12\tpct_Sc_34\tpct_Sc_cross\tpct_Sn_AB\tpct_Sn_CD\tpct_Sn_cross\n";

    auto pct = [](int c, int d) { return (c > 0) ? (100.0 * d / c) : -1.0; };
    auto dump = [&](const char* cname, const std::vector<WinVCF>& vec, int maxb) {
        for (int b = 0; b < maxb; ++b) {
            const auto& w = vec[b];
            fout << cname << "\t" << (b * 100000LL) << "\t" << w.n_records << "\t" << w.n_lv0_snp << "\t" << w.n_sv_ge50;
            for (int h = 0; h < 15; ++h) fout << "\t" << w.hap_cov[h];
            fout << std::fixed << std::setprecision(3)
                 << "\t" << pct(w.sd_AB_called, w.sd_AB_diff)
                 << "\t" << pct(w.sd25_12_called, w.sd25_12_diff)
                 << "\t" << pct(w.sd25_34_called, w.sd25_34_diff)
                 << "\t" << pct(w.sd25_cross_called, w.sd25_cross_diff)
                 << "\t" << pct(w.sc_12_called, w.sc_12_diff)
                 << "\t" << pct(w.sc_34_called, w.sc_34_diff)
                 << "\t" << pct(w.sc_cross_called, w.sc_cross_diff)
                 << "\t" << pct(w.sn_AB_called, w.sn_AB_diff)
                 << "\t" << pct(w.sn_CD_called, w.sn_CD_diff)
                 << "\t" << pct(w.sn_cross_called, w.sn_cross_diff) << "\n";
        }
    };
    dump("chr24", w24, 412);
    dump("chr25", w25, 398);
    std::cerr << "Done chr24/chr25 VCF 100-kb scan!\n";
    return 0;
}
