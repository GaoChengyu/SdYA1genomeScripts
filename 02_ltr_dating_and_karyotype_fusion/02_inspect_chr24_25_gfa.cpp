/*
==============================================================================
Program 02: GFA Walk Audit for Chromosomes 24 and 25 Across 16 Haplotypes
==============================================================================
Purpose:
  Streams compressed GFA W-lines for chr24 and chr25 subgraphs to quantify
  walk presence, exact aligned sequence spans, haplotype coverage, and the
  partitioning exclusion of SdYA1 fused haplotypes C and D (uniqueness < 2.0).

Manuscript Mapping:
  Results Section 2, Fig. 2a, and Table S2.

Compilation:
  c++ -O2 -std=c++17 02_inspect_chr24_25_gfa.cpp -lz -o inspect_chr24_25_gfa

Usage:
  ./inspect_chr24_25_gfa <sdavPan.renamed.gfa.gz> <node_len.npy> <out_dir>
==============================================================================
*/

#include <zlib.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

std::vector<int64_t> load_node_len_npy(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) throw std::runtime_error("Cannot open " + path);
    char magic[6];
    ifs.read(magic, 6);
    uint8_t ver[2];
    ifs.read(reinterpret_cast<char*>(ver), 2);
    uint32_t hlen = 0;
    if (ver[0] == 1) {
        uint16_t h16 = 0;
        ifs.read(reinterpret_cast<char*>(&h16), 2);
        hlen = h16;
    } else {
        ifs.read(reinterpret_cast<char*>(&hlen), 4);
    }
    std::string header(hlen, '\0');
    ifs.read(&header[0], hlen);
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
    std::string sample;
    int hap = 0;
    std::string seqid;
    int64_t start = 0;
    int64_t end = 0;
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

    std::vector<int64_t> node_len = load_node_len_npy(npy_path);
    std::cerr << "Loaded node_len (int64): " << node_len.size() << " nodes\n";

    gzFile gz = gzopen(gfa_path.c_str(), "rb");
    if (!gz) { std::cerr << "Failed to open GFA\n"; return 1; }
    gzbuffer(gz, 4 * 1024 * 1024);

    std::vector<WalkRec> target_walks;
    std::string line;
    const size_t BUFSZ = 1024 * 1024;
    std::vector<char> buf(BUFSZ);
    line.reserve(1024 * 1024);

    auto process_line = [&](const std::string& s) {
        if (s.empty() || s[0] != 'W') return;
        size_t p1 = s.find('\t', 2);
        size_t p2 = s.find('\t', p1 + 1);
        size_t p3 = s.find('\t', p2 + 1);
        size_t p4 = s.find('\t', p3 + 1);
        size_t p5 = s.find('\t', p4 + 1);
        if (p1 == std::string::npos || p5 == std::string::npos) return;
        std::string sample = s.substr(2, p1 - 2);
        int hap = std::stoi(s.substr(p1 + 1, p2 - p1 - 1));
        std::string seqid = s.substr(p2 + 1, p3 - p2 - 1);
        if (seqid != "chr24" && seqid != "chr25") return;

        WalkRec w;
        w.sample = sample;
        w.hap = hap;
        w.seqid = seqid;
        w.start = std::stoll(s.substr(p3 + 1, p4 - p3 - 1));
        w.end = std::stoll(s.substr(p4 + 1, p5 - p4 - 1));
        const char* p = s.c_str() + p5 + 1;
        const char* endp = s.c_str() + s.size();
        while (p < endp) {
            int8_t ori = (*p == '>') ? 1 : -1;
            ++p;
            uint32_t nid = 0;
            while (p < endp && *p >= '0' && *p <= '9') {
                nid = nid * 10 + static_cast<uint32_t>(*p - '0');
                ++p;
            }
            if (nid > 0) w.steps.push_back({nid, ori});
        }
        target_walks.push_back(std::move(w));
    };

    while (true) {
        int nread = gzread(gz, buf.data(), BUFSZ);
        if (nread < 0) { std::cerr << "gzread error\n"; return 1; }
        if (nread == 0) break;
        const char* cur = buf.data();
        const char* end = cur + nread;
        while (cur < end) {
            const char* nl = static_cast<const char*>(memchr(cur, '\n', end - cur));
            if (nl) {
                line.append(cur, nl - cur);
                process_line(line);
                line.clear();
                cur = nl + 1;
            } else {
                line.append(cur, end - cur);
                break;
            }
        }
    }
    if (!line.empty()) process_line(line);
    gzclose(gz);

    struct RefNodeInfo { uint8_t chr = 0; int64_t pos = 0; int8_t ori = 1; };
    std::unordered_map<uint32_t, RefNodeInfo> ref_nodes;
    for (const auto& w : target_walks) {
        if (w.sample == "Sd_hapA" && (w.seqid == "chr24" || w.seqid == "chr25")) {
            uint8_t c = (w.seqid == "chr24") ? 24 : 25;
            int64_t pos = w.start;
            for (const auto& st : w.steps) {
                uint32_t nid = st.first;
                int64_t len = (nid >= 1 && nid <= node_len.size()) ? node_len[nid - 1] : 0;
                if (ref_nodes.find(nid) == ref_nodes.end()) {
                    ref_nodes[nid] = {c, pos, st.second};
                }
                pos += len;
            }
            std::cerr << "Ref " << w.seqid << " computed_len=" << pos << " expected_end=" << w.end << "\n";
        }
    }

    std::ofstream fsum(out_dir + "/chr24_25_gfa_walks_summary.tsv");
    fsum << "sample\thap\tgfa_seqid\tstart\tend\tn_steps\ttotal_bp\t"
         << "chr24_shared_bp\tchr24_ref_min_bp\tchr24_ref_max_bp\t"
         << "chr25_shared_bp\tchr25_ref_min_bp\tchr25_ref_max_bp\tnonref_bp\t"
         << "chr24_same_ori_bp\tchr24_rev_ori_bp\tchr25_same_ori_bp\tchr25_rev_ori_bp\n";

    std::ofstream fbin(out_dir + "/chr24_25_gfa_walk_500kb_query_bins.tsv");
    fbin << "sample\tgfa_seqid\tbin_mb\tbin_bp\tchr24_bp\tchr25_bp\tnonref_bp\t"
         << "chr24_ref_min\tchr24_ref_max\tchr25_ref_min\tchr25_ref_max\t"
         << "chr24_ori_net\tchr25_ori_net\n";

    // Also store non-ref node sets for chr24 walks to inspect shared sequence inside fused arms!
    std::vector<std::unordered_set<uint32_t>> nonref_sets(target_walks.size());

    for (size_t wi = 0; wi < target_walks.size(); ++wi) {
        const auto& w = target_walks[wi];
        int64_t pos = 0, c24_bp = 0, c25_bp = 0, nr_bp = 0;
        int64_t min24 = 9e15, max24 = -1, min25 = 9e15, max25 = -1;
        int64_t c24_same = 0, c24_rev = 0, c25_same = 0, c25_rev = 0;
        int max_qbin = static_cast<int>((w.end + 499999) / 500000) + 2;
        struct QBin {
            int64_t tot = 0, c24 = 0, c25 = 0, nr = 0;
            int64_t min24 = 9e15, max24 = -1, min25 = 9e15, max25 = -1;
            int64_t ori24 = 0, ori25 = 0;
        };
        std::vector<QBin> qbins(max_qbin);

        for (const auto& st : w.steps) {
            uint32_t nid = st.first;
            int64_t len = (nid >= 1 && nid <= node_len.size()) ? node_len[nid - 1] : 0;
            int qb = std::min(max_qbin - 1, static_cast<int>(pos / 500000));
            qbins[qb].tot += len;

            auto it = ref_nodes.find(nid);
            if (it != ref_nodes.end()) {
                const auto& rn = it->second;
                int8_t rel = (st.second == rn.ori) ? 1 : -1;
                if (rn.chr == 24) {
                    c24_bp += len;
                    min24 = std::min(min24, rn.pos);
                    max24 = std::max(max24, rn.pos + len);
                    if (rel > 0) c24_same += len; else c24_rev += len;
                    qbins[qb].c24 += len;
                    qbins[qb].min24 = std::min(qbins[qb].min24, rn.pos);
                    qbins[qb].max24 = std::max(qbins[qb].max24, rn.pos + len);
                    qbins[qb].ori24 += rel * len;
                } else {
                    c25_bp += len;
                    min25 = std::min(min25, rn.pos);
                    max25 = std::max(max25, rn.pos + len);
                    if (rel > 0) c25_same += len; else c25_rev += len;
                    qbins[qb].c25 += len;
                    qbins[qb].min25 = std::min(qbins[qb].min25, rn.pos);
                    qbins[qb].max25 = std::max(qbins[qb].max25, rn.pos + len);
                    qbins[qb].ori25 += rel * len;
                }
            } else {
                nr_bp += len;
                qbins[qb].nr += len;
                if (w.seqid == "chr24") nonref_sets[wi].insert(nid);
            }
            pos += len;
        }

        fsum << w.sample << "\t" << w.hap << "\t" << w.seqid << "\t" << w.start << "\t" << w.end << "\t"
             << w.steps.size() << "\t" << pos << "\t"
             << c24_bp << "\t" << (max24 >= 0 ? min24 : -1) << "\t" << max24 << "\t"
             << c25_bp << "\t" << (max25 >= 0 ? min25 : -1) << "\t" << max25 << "\t"
             << nr_bp << "\t" << c24_same << "\t" << c24_rev << "\t" << c25_same << "\t" << c25_rev << "\n";

        for (int qb = 0; qb < max_qbin; ++qb) {
            if (qbins[qb].tot == 0) continue;
            fbin << w.sample << "\t" << w.seqid << "\t" << (qb * 0.5) << "\t" << qbins[qb].tot << "\t"
                 << qbins[qb].c24 << "\t" << qbins[qb].c25 << "\t" << qbins[qb].nr << "\t"
                 << (qbins[qb].max24 >= 0 ? qbins[qb].min24 : -1) << "\t" << qbins[qb].max24 << "\t"
                 << (qbins[qb].max25 >= 0 ? qbins[qb].min25 : -1) << "\t" << qbins[qb].max25 << "\t"
                 << qbins[qb].ori24 << "\t" << qbins[qb].ori25 << "\n";
        }
    }

    // Output pairwise shared nonref_bp among all 14 chr24 walks (to see if fused arms align with each other!)
    std::ofstream fnr(out_dir + "/chr24_nonref_pairwise_shared_bp.tsv");
    fnr << "walk_a\twalk_b\tnonref_a_bp\tnonref_b_bp\tshared_nonref_bp\tjaccard\n";
    for (size_t i = 0; i < target_walks.size(); ++i) {
        if (target_walks[i].seqid != "chr24") continue;
        int64_t tot_a = 0;
        for (uint32_t nid : nonref_sets[i]) tot_a += node_len[nid - 1];
        for (size_t j = i + 1; j < target_walks.size(); ++j) {
            if (target_walks[j].seqid != "chr24") continue;
            int64_t tot_b = 0, sh = 0;
            for (uint32_t nid : nonref_sets[j]) {
                int64_t l = node_len[nid - 1];
                tot_b += l;
                if (nonref_sets[i].count(nid)) sh += l;
            }
            double jac = (tot_a + tot_b - sh > 0) ? static_cast<double>(sh) / (tot_a + tot_b - sh) : 0.0;
            fnr << target_walks[i].sample << "\t" << target_walks[j].sample << "\t"
                << tot_a << "\t" << tot_b << "\t" << sh << "\t" << std::fixed << std::setprecision(4) << jac << "\n";
        }
    }

    std::cerr << "Done exact int64 GFA walk inspection!\n";
    return 0;
}
