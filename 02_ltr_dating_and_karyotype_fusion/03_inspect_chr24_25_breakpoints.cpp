/*
==============================================================================
Program 03: Single-Base Fusion Breakpoint & Alignment Span Profiling (chr24/chr25)
==============================================================================
Purpose:
  Maps all in-graph GFA haplotype walks onto reference SdYA1 haplotype-A
  coordinates along chr24 (0-41.15 Mb) and chr25 (0-39.8 Mb) in 100-kb bins,
  pinpointing the exact 34.777 Mb collinearity termination and the shared
  4.12 Mb (34.78-38.90 Mb) + 1.80 Mb (39.35-41.15 Mb) deletion zones separated
  by the conserved 44-kb micro-island across all six in-graph fused haplotypes.

Manuscript Mapping:
  Results Section 2, Fig. 2b-c, and Table S2.

Compilation:
  c++ -O2 -std=c++17 03_inspect_chr24_25_breakpoints.cpp -lz -o inspect_chr24_25_breakpoints

Usage:
  ./inspect_chr24_25_breakpoints <sdavPan.renamed.gfa.gz> <node_len.npy> <out_dir>
==============================================================================
*/

#include <zlib.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

std::vector<int64_t> load_node_len_npy(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    char magic[6]; ifs.read(magic, 6);
    uint8_t ver[2]; ifs.read(reinterpret_cast<char*>(ver), 2);
    uint32_t hlen = 0;
    if (ver[0] == 1) { uint16_t h16 = 0; ifs.read(reinterpret_cast<char*>(&h16), 2); hlen = h16; }
    else { ifs.read(reinterpret_cast<char*>(&hlen), 4); }
    std::string header(hlen, '\0'); ifs.read(&header[0], hlen);
    size_t lp = header.find('('), rp = header.find(')');
    std::string inner = header.substr(lp + 1, rp - lp - 1);
    size_t cpos = inner.find(',');
    if (cpos != std::string::npos) inner = inner.substr(0, cpos);
    uint64_t n = std::stoull(inner);
    std::vector<int64_t> arr(n);
    ifs.read(reinterpret_cast<char*>(arr.data()), n * sizeof(int64_t));
    return arr;
}

struct WalkRec {
    std::string sample, seqid;
    int64_t start = 0, end = 0;
    std::vector<std::pair<uint32_t, int8_t>> steps;
};

} // namespace

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <sdavPan.renamed.gfa.gz> <node_len.npy> <out_dir>\n";
        return 1;
    }
    const std::string gfa_path = argv[1];
    const std::string npy_path = argv[2];
    const std::string out_dir = argv[3];

    auto node_len = load_node_len_npy(npy_path);
    gzFile gz = gzopen(gfa_path.c_str(), "rb");
    gzbuffer(gz, 4 * 1024 * 1024);

    std::vector<WalkRec> walks;
    std::string line;
    const size_t BUFSZ = 1024 * 1024;
    std::vector<char> buf(BUFSZ);
    line.reserve(1024 * 1024);

    auto proc = [&](const std::string& s) {
        if (s.empty() || s[0] != 'W') return;
        size_t p1 = s.find('\t', 2), p2 = s.find('\t', p1 + 1), p3 = s.find('\t', p2 + 1);
        size_t p4 = s.find('\t', p3 + 1), p5 = s.find('\t', p4 + 1);
        if (p1 == std::string::npos || p5 == std::string::npos) return;
        std::string sample = s.substr(2, p1 - 2);
        std::string seqid = s.substr(p2 + 1, p3 - p2 - 1);
        if (seqid != "chr24" && seqid != "chr25") return;
        WalkRec w;
        w.sample = sample; w.seqid = seqid;
        w.start = std::stoll(s.substr(p3 + 1, p4 - p3 - 1));
        w.end = std::stoll(s.substr(p4 + 1, p5 - p4 - 1));
        const char* p = s.c_str() + p5 + 1;
        const char* ep = s.c_str() + s.size();
        while (p < ep) {
            int8_t ori = (*p == '>') ? 1 : -1; ++p;
            uint32_t nid = 0;
            while (p < ep && *p >= '0' && *p <= '9') { nid = nid * 10 + (*p - '0'); ++p; }
            if (nid > 0) w.steps.push_back({nid, ori});
        }
        walks.push_back(std::move(w));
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

    struct RefNode { uint8_t chr; int64_t pos; int8_t ori; };
    std::unordered_map<uint32_t, RefNode> ref_map;
    for (const auto& w : walks) {
        if (w.sample == "Sd_hapA") {
            uint8_t c = (w.seqid == "chr24") ? 24 : 25;
            int64_t pos = w.start;
            for (const auto& st : w.steps) {
                int64_t l = node_len[st.first - 1];
                if (ref_map.find(st.first) == ref_map.end()) ref_map[st.first] = {c, pos, st.second};
                pos += l;
            }
        }
    }

    // 1. Inspect exact chr24_ref positions visited on >34 Mb in ALL chr24 walks, and exact transition query pos
    std::ofstream fb(out_dir + "/chr24_fusion_breakpoint_detail.tsv");
    fb << "sample\twalk_len\tfirst_c24_qpos\tfirst_c24_rpos\tlast_c24_qpos\tlast_c24_rpos\t"
       << "main_block_qstart\tmain_block_qend\tmain_block_rstart\tmain_block_rend\t"
       << "distal_scattered_hits_gt35Mb\n";

    // Also compute ref 100kb coverage on chr24 and chr25 across all walks
    int n24 = 412, n25 = 398;
    std::vector<std::vector<int64_t>> cov24(walks.size(), std::vector<int64_t>(n24, 0));
    std::vector<std::vector<int64_t>> cov25(walks.size(), std::vector<int64_t>(n25, 0));

    for (size_t wi = 0; wi < walks.size(); ++wi) {
        const auto& w = walks[wi];
        int64_t pos = 0;
        int64_t first_qp = -1, first_rp = -1, last_qp = -1, last_rp = -1;
        // Track contiguous 100-kb query blocks with >= 5 kb chr24 ref alignment
        int nb = (w.end / 100000) + 2;
        std::vector<int64_t> qcov(nb, 0), qrmin(nb, 9e15), qrmax(nb, -1);
        int64_t dist_hits_bp = 0;
        std::vector<std::string> dist_examples;

        for (const auto& st : w.steps) {
            int64_t l = node_len[st.first - 1];
            auto it = ref_map.find(st.first);
            if (it != ref_map.end()) {
                if (it->second.chr == 24 && w.seqid == "chr24") {
                    if (first_qp < 0) { first_qp = pos; first_rp = it->second.pos; }
                    last_qp = pos + l; last_rp = it->second.pos + l;
                    int qb = std::min(nb - 1, static_cast<int>(pos / 100000));
                    qcov[qb] += l;
                    qrmin[qb] = std::min(qrmin[qb], it->second.pos);
                    qrmax[qb] = std::max(qrmax[qb], it->second.pos + l);
                    int rb = std::min(n24 - 1, static_cast<int>(it->second.pos / 100000));
                    cov24[wi][rb] += l;
                    if (it->second.pos >= 35000000) {
                        dist_hits_bp += l;
                        if (dist_examples.size() < 6) {
                            dist_examples.push_back(std::to_string(pos/1000) + "kb->ref" + std::to_string(it->second.pos) + "(" + std::to_string(l) + "bp)");
                        }
                    }
                } else if (it->second.chr == 25 && w.seqid == "chr25") {
                    int rb = std::min(n25 - 1, static_cast<int>(it->second.pos / 100000));
                    cov25[wi][rb] += l;
                }
            }
            pos += l;
        }

        if (w.seqid == "chr24") {
            // Find main aligned block (> 1 kb per 100kb bin)
            int mb0 = -1, mb1 = -1;
            int64_t mrmin = 9e15, mrmax = -1;
            for (int b = 0; b < nb; ++b) {
                if (qcov[b] >= 5000) {
                    if (mb0 < 0) mb0 = b;
                    mb1 = b;
                    mrmin = std::min(mrmin, qrmin[b]);
                    mrmax = std::max(mrmax, qrmax[b]);
                }
            }
            std::string ex;
            for (size_t k = 0; k < dist_examples.size(); ++k) {
                if (k) ex += ";";
                ex += dist_examples[k];
            }
            fb << w.sample << "\t" << w.end << "\t" << first_qp << "\t" << first_rp << "\t"
               << last_qp << "\t" << last_rp << "\t"
               << (mb0 * 100000LL) << "\t" << ((mb1 + 1) * 100000LL) << "\t"
               << mrmin << "\t" << mrmax << "\t" << dist_hits_bp << " (" << ex << ")\n";
        }
    }

    std::ofstream fref(out_dir + "/chr24_25_ref_100kb_walk_coverage.tsv");
    fref << "ref_chr\tbin_start";
    for (const auto& w : walks) fref << "\t" << w.sample << "|" << w.seqid;
    fref << "\n";
    for (int b = 0; b < n24; ++b) {
        fref << "chr24\t" << (b * 100000LL);
        for (size_t wi = 0; wi < walks.size(); ++wi) fref << "\t" << cov24[wi][b];
        fref << "\n";
    }
    for (int b = 0; b < n25; ++b) {
        fref << "chr25\t" << (b * 100000LL);
        for (size_t wi = 0; wi < walks.size(); ++wi) fref << "\t" << cov25[wi][b];
        fref << "\n";
    }
    std::cerr << "Done breakpoint detail!\n";
    return 0;
}
