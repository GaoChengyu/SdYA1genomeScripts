/*
==============================================================================
Program 04: Non-Reference Node Sharing Audit Across chr24 Breakpoint Zones
==============================================================================
Purpose:
  Tests node-level sharing among the six in-graph fused haplotypes (Sd25_hap1/2,
  Sc_Hap3/4, Sn_hapA/B) within the chr24 junction transition zone (~34.78-38.90 Mb)
  and micro-island (38.90-39.35 Mb) to distinguish true shared ancestral sequence
  deletions from divergent alternative-arm assembly paths.

Manuscript Mapping:
  Results Section 2 and Table S2.

Compilation:
  c++ -O2 -std=c++17 04_inspect_chr24_2zone_sharing.cpp -lz -o inspect_chr24_2zone_sharing

Usage:
  ./inspect_chr24_2zone_sharing <sdavPan.renamed.gfa.gz> <node_len.npy> <out_dir>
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
#include <unordered_map>
#include <unordered_set>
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
    std::vector<uint32_t> nids;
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
        if (seqid != "chr24") return;
        WalkRec w;
        w.sample = sample; w.seqid = seqid;
        w.start = std::stoll(s.substr(p3 + 1, p4 - p3 - 1));
        w.end = std::stoll(s.substr(p4 + 1, p5 - p4 - 1));
        const char* p = s.c_str() + p5 + 1;
        const char* ep = s.c_str() + s.size();
        while (p < ep) {
            ++p;
            uint32_t nid = 0;
            while (p < ep && *p >= '0' && *p <= '9') { nid = nid * 10 + (*p - '0'); ++p; }
            if (nid > 0) w.nids.push_back(nid);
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

    std::unordered_set<uint32_t> ref24;
    for (const auto& w : walks) {
        if (w.sample == "Sd_hapA") {
            for (uint32_t nid : w.nids) ref24.insert(nid);
        }
    }

    // For the 6 fused haplotypes, split nonref nodes into:
    // Zone1 (~4.1Mb transition zone between chr24:34.78Mb collinear end and 39.31Mb micro-island)
    // Zone2 (~30Mb / ~17Mb distal fused arm past 39.31Mb micro-island)
    struct FusedZones {
        std::string name;
        std::unordered_set<uint32_t> z1, z2;
        int64_t z1_bp = 0, z2_bp = 0;
        int64_t q_split1 = 0, q_split2 = 0; // exact transition query bp
    };
    std::vector<FusedZones> fz;
    for (const auto& w : walks) {
        bool is_rev_fused = (w.sample == "Sc_Hap3" || w.sample == "Sc_Hap4" || w.sample == "Sd25_hap1" || w.sample == "Sd25_hap2");
        bool is_fwd_fused = (w.sample == "Sn_hapA" || w.sample == "Sn_hapB");
        if (!is_rev_fused && !is_fwd_fused) continue;

        // First find exact first and last ref24 positions in query space
        int64_t pos = 0;
        int64_t first_ref_q = -1, last_ref_q = -1;
        // Find where the main collinear block (gap < 1Mb) starts (rev) or ends (fwd)
        std::vector<int64_t> ref_qpos;
        for (uint32_t nid : w.nids) {
            int64_t l = node_len[nid - 1];
            if (ref24.count(nid)) {
                if (first_ref_q < 0) first_ref_q = pos;
                last_ref_q = pos + l;
                ref_qpos.push_back(pos);
            }
            pos += l;
        }
        // Find large (>1 Mb) internal gap separating micro-island from main block
        int64_t gap_a = -1, gap_b = -1;
        for (size_t k = 1; k < ref_qpos.size(); ++k) {
            if (ref_qpos[k] - ref_qpos[k - 1] > 1000000) {
                gap_a = ref_qpos[k - 1];
                gap_b = ref_qpos[k];
                break;
            }
        }
        FusedZones rec;
        rec.name = w.sample;
        rec.q_split1 = is_rev_fused ? first_ref_q : gap_a;
        rec.q_split2 = is_rev_fused ? gap_b : last_ref_q;

        pos = 0;
        for (uint32_t nid : w.nids) {
            int64_t l = node_len[nid - 1];
            if (!ref24.count(nid)) {
                if (is_rev_fused) {
                    if (pos < first_ref_q) { rec.z2.insert(nid); }
                    else if (pos >= first_ref_q && pos < gap_b) { rec.z1.insert(nid); }
                } else {
                    if (pos > gap_a && pos <= last_ref_q) { rec.z1.insert(nid); }
                    else if (pos > last_ref_q) { rec.z2.insert(nid); }
                }
            }
            pos += l;
        }
        for (uint32_t nid : rec.z1) rec.z1_bp += node_len[nid - 1];
        for (uint32_t nid : rec.z2) rec.z2_bp += node_len[nid - 1];
        std::cerr << rec.name << " first_ref_q=" << first_ref_q << " gap=(" << gap_a << "," << gap_b << ") last_ref_q=" << last_ref_q
                  << " z1_bp=" << rec.z1_bp << " z2_bp=" << rec.z2_bp << "\n";
        fz.push_back(std::move(rec));
    }

    std::ofstream fout(out_dir + "/chr24_fused_2zone_sharing.tsv");
    fout << "zone\thap_a\thap_b\tbp_a\tbp_b\tshared_bp\tjaccard\n";
    for (int z = 1; z <= 2; ++z) {
        for (size_t i = 0; i < fz.size(); ++i) {
            for (size_t j = i + 1; j < fz.size(); ++j) {
                const auto& sa = (z == 1) ? fz[i].z1 : fz[i].z2;
                const auto& sb = (z == 1) ? fz[j].z1 : fz[j].z2;
                int64_t bpa = (z == 1) ? fz[i].z1_bp : fz[i].z2_bp;
                int64_t bpb = (z == 1) ? fz[j].z1_bp : fz[j].z2_bp;
                int64_t sh = 0;
                for (uint32_t nid : sa) if (sb.count(nid)) sh += node_len[nid - 1];
                double jac = (bpa + bpb - sh > 0) ? static_cast<double>(sh) / (bpa + bpb - sh) : 0.0;
                fout << (z == 1 ? "Zone1_junction_4Mb" : "Zone2_fused_chr25_arm") << "\t"
                     << fz[i].name << "\t" << fz[j].name << "\t" << bpa << "\t" << bpb << "\t" << sh << "\t"
                     << std::fixed << std::setprecision(4) << jac << "\n";
            }
        }
    }
    return 0;
}
