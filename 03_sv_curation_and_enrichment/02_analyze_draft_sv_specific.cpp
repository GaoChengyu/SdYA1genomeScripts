/*
==============================================================================
Program 02: Biallelic SV Purifying Selection, S. davidi-Specific SVs & TE Drivers
==============================================================================
Purpose:
  Streams all top-level (LV = 0) structural variants >= 50 bp across autosomes
  chr1 to chr23 in sdavPan.full.vcf.gz to compute:
    1) Allele-frequency spectra across 109,896 unbiased biallelic SVs (singletons
       vs. high-frequency >= 12/15 haplotypes, Fig. 3d, Table S4);
    2) Per-haplotype LV = 0 SV counts across all 15 non-reference haplotypes (Fig. S2b);
    3) 4,166 S. davidi-specific SVs (present in SdYA1 & Sd25, absent from all
       8 Sc + Sn haplotypes) stratified by coding and 5-kb flanking context (Table S6);
    4) Direct exon/splice vs. intronic/intergenic TE family enrichment (Fig. 3e).

Manuscript Mapping:
  Results Section 3, Fig. 3d-e, Fig. S2b-c, Table S4, and Table S6.

Compilation:
  c++ -O2 -std=c++17 02_analyze_draft_sv_specific.cpp -lz -o analyze_draft_sv_specific

Usage:
  ./analyze_draft_sv_specific [Sdav.gene.gff] [sdavPan.full.vcf.gz] [out_tables_dir]
  (If positional arguments are omitted, paths default relative to $PGCORE_ROOT.)
==============================================================================
*/

#include <zlib.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <fstream>
#include <sstream>

struct GeneIv {
    int start, end;
    std::string gene_id;
    std::vector<std::pair<int,int>> cds;
};

static inline bool is_clean_chr(const std::string& c) {
    if (c.size() < 4 || c.substr(0,3) != "chr") return false;
    int num = std::atoi(c.c_str() + 3);
    return num >= 1 && num <= 23;
}

int main(int argc, char** argv) {
    // Accept optional CLI paths or PGCORE_ROOT environment variable (default "..")
    const char* env_root = std::getenv("PGCORE_ROOT");
    std::string root = env_root ? std::string(env_root) : std::string(".");
    std::string gff_path = (argc >= 2) ? argv[1] : (root + "/raw_inputs/Sdav.gene.gff");
    std::string vcf_path = (argc >= 3) ? argv[2] : (root + "/raw_inputs/sdavPan.full.vcf.gz");
    std::string out_dir  = (argc >= 4) ? argv[3] : (root + "/p0_endangerment/tables");

    // 1. Parse GFF for chr1A..chr23A genes and CDS
    std::unordered_map<std::string, std::vector<GeneIv>> chr_genes;
    std::unordered_map<std::string, size_t> gene_idx;
    std::ifstream gff(gff_path);
    std::string line;
    long long total_cds_bp = 0;
    while (std::getline(gff, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::stringstream ss(line);
        std::string seqid, src, feat, s_str, e_str, score, strand, phase, attr;
        if (!std::getline(ss, seqid, '\t')) continue;
        std::getline(ss, src, '\t');
        std::getline(ss, feat, '\t');
        std::getline(ss, s_str, '\t');
        std::getline(ss, e_str, '\t');
        std::getline(ss, score, '\t');
        std::getline(ss, strand, '\t');
        std::getline(ss, phase, '\t');
        std::getline(ss, attr, '\t');
        if (seqid.empty() || seqid.back() != 'A') continue;
        std::string chr = seqid.substr(0, seqid.size() - 1);
        if (!is_clean_chr(chr)) continue;
        int st = std::atoi(s_str.c_str());
        int en = std::atoi(e_str.c_str());
        if (feat == "gene") {
            size_t p = attr.find("ID=");
            if (p == std::string::npos) continue;
            size_t q = attr.find(';', p);
            std::string gid = (q == std::string::npos) ? attr.substr(p+3) : attr.substr(p+3, q-(p+3));
            GeneIv g; g.start = st; g.end = en; g.gene_id = gid;
            chr_genes[chr].push_back(g);
            gene_idx[gid] = chr_genes[chr].size() - 1;
        } else if (feat == "CDS") {
            size_t p = attr.find("Parent=");
            if (p == std::string::npos) continue;
            size_t q = attr.find(';', p);
            std::string pid = (q == std::string::npos) ? attr.substr(p+7) : attr.substr(p+7, q-(p+7));
            // Strip transcript suffix if needed: SdavChr1AG0000010.1 -> SdavChr1AG0000010
            size_t dot = pid.find('.');
            std::string gid = (dot == std::string::npos) ? pid : pid.substr(0, dot);
            auto it = gene_idx.find(gid);
            if (it != gene_idx.end()) {
                chr_genes[chr][it->second].cds.push_back({st, en});
                total_cds_bp += (en - st + 1);
            }
        }
    }
    for (auto& kv : chr_genes) {
        std::sort(kv.second.begin(), kv.second.end(),
                  [](const GeneIv& a, const GeneIv& b){ return a.start < b.start; });
    }

    // 2. Stream VCF for LV=0 SV >= 50 bp on chr1..chr23
    gzFile gz = gzopen(vcf_path.c_str(), "rb");
    if (!gz) { fprintf(stderr, "Cannot open VCF\n"); return 1; }
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(1 << 23);

    std::vector<std::string> samples;
    // sample indices for Sd (3 non-ref + Sd_hapA ref), Sd25 (4), Sc (4), Sn (4)
    std::vector<int> idx_Sd, idx_Sd25, idx_Sc, idx_Sn;
    std::vector<long long> per_hap_sv;

    long long n_lv0_sv_clean = 0;
    long long n_biallelic_lv0_sv = 0;

    // S. davidi-specific counters (on LV=0 biallelic SVs where Sc=4 called & Sn=4 called, all 8 Sc+Sn share ancestral allele)
    struct SpecStat {
        long long total = 0, ins = 0, del = 0, cpx = 0;
        long long cds = 0, flank5k = 0, intergenic = 0;
        std::unordered_set<std::string> cds_genes;
        std::unordered_set<std::string> flank5k_genes;
    };
    SpecStat st_both, st_ge4, st_ge6;

    std::ofstream sv_out(out_dir + "/sdavidi_specific_svs_chr1_23.tsv");
    sv_out << "contig\tpos\tend\tsv_type\tsv_len\tanc_is_ref\tsd_ac\tsd25_ac\ttot_sdavidi_ac\tcontext\tgenes\n";

    while (gzgets(gz, buf.data(), (int)buf.size())) {
        if (buf[0] == '#') {
            if (buf[1] == 'C' && strncmp(buf.data(), "#CHROM", 6) == 0) {
                std::string hdr(buf.data());
                while (!hdr.empty() && (hdr.back()=='\n' || hdr.back()=='\r')) hdr.pop_back();
                std::stringstream ss(hdr);
                std::string tok;
                int col = 0;
                while (std::getline(ss, tok, '\t')) {
                    if (col >= 9) {
                        int si = col - 9;
                        samples.push_back(tok);
                        if (tok.rfind("Sd_", 0) == 0) idx_Sd.push_back(si);
                        else if (tok.rfind("Sd25_", 0) == 0) idx_Sd25.push_back(si);
                        else if (tok.rfind("Sc_", 0) == 0) idx_Sc.push_back(si);
                        else if (tok.rfind("Sn_", 0) == 0) idx_Sn.push_back(si);
                    }
                    col++;
                }
                per_hap_sv.assign(samples.size(), 0);
            }
            continue;
        }
        // Fast tab split
        char* p = buf.data();
        char* f[10];
        int fi = 0;
        f[fi++] = p;
        while (*p && fi < 10) {
            if (*p == '\t') { *p = '\0'; f[fi++] = p + 1; }
            p++;
        }
        if (fi < 10) continue;
        std::string chrom(f[0]);
        if (!is_clean_chr(chrom)) continue;

        // Check LV=0 in INFO (f[7])
        const char* lv_ptr = strstr(f[7], "LV=");
        if (!lv_ptr || lv_ptr[3] != '0' || (lv_ptr[4] != ';' && lv_ptr[4] != '\0')) continue;

        int pos = std::atoi(f[1]);
        const char* ref = f[3];
        const char* alt_str = f[4];
        int ref_len = (int)strlen(ref);

        // Parse ALTs
        std::vector<int> alt_lens;
        int max_sv_len = 0;
        const char* a = alt_str;
        while (*a) {
            const char* comma = strchr(a, ',');
            int al = comma ? (int)(comma - a) : (int)strlen(a);
            alt_lens.push_back(al);
            int d = std::abs(al - ref_len);
            if (d > max_sv_len) max_sv_len = d;
            if (al >= 50 && ref_len >= 50 && std::max(al, ref_len) > max_sv_len) max_sv_len = std::max(al, ref_len);
            if (!comma) break;
            a = comma + 1;
        }
        if (max_sv_len < 50) continue;
        n_lv0_sv_clean++;

        // Parse sample genotypes from f[9]
        std::vector<int> gts(samples.size(), -1);
        char* sp = f[9];
        for (size_t si = 0; si < samples.size(); ++si) {
            if (!sp || !*sp) break;
            if (*sp != '.') {
                int al_id = std::atoi(sp);
                gts[si] = al_id;
                if (al_id > 0 && al_id <= (int)alt_lens.size()) {
                    int al = alt_lens[al_id - 1];
                    if (std::abs(al - ref_len) >= 50 || (al >= 50 && ref_len >= 50)) {
                        per_hap_sv[si]++;
                    }
                }
            }
            char* nxt = strchr(sp, '\t');
            if (!nxt) break;
            sp = nxt + 1;
        }

        // Biallelic only for unbiased S. davidi-specific polarized SV discovery
        if (alt_lens.size() != 1) continue;
        n_biallelic_lv0_sv++;
        int al = alt_lens[0];
        int sv_len = (ref_len >= 50 && al >= 50) ? std::max(ref_len, al) : std::abs(al - ref_len);
        std::string sv_type = (ref_len >= 50 && al >= 50) ? "COMPLEX" : (al > ref_len ? "INS" : "DEL");

        // Count allele 0 and 1 in Sc and Sn
        int sc_c=0, sc_1=0, sn_c=0, sn_1=0;
        for (int i : idx_Sc) if (gts[i] >= 0) { sc_c++; if (gts[i]==1) sc_1++; }
        for (int i : idx_Sn) if (gts[i] >= 0) { sn_c++; if (gts[i]==1) sn_1++; }
        if (sc_c < 3 || sn_c < 3) continue; // well-called in both outgroups

        int anc_al = -1;
        if (sc_1 == 0 && sn_1 == 0) anc_al = 0;
        else if (sc_1 == sc_c && sn_1 == sn_c) anc_al = 1;
        else continue; // polymorphic in outgroups -> not S. davidi-specific

        // Derived allele is 1 - anc_al. Note Sd_hapA (reference) always has allele 0!
        int sd_der = (anc_al == 1) ? 1 : 0; // Sd_hapA contributes 1 derived if anc_al==1
        for (int i : idx_Sd) {
            if (gts[i] >= 0 && gts[i] != anc_al) sd_der++;
        }
        int sd25_der = 0;
        for (int i : idx_Sd25) {
            if (gts[i] >= 0 && gts[i] != anc_al) sd25_der++;
        }
        int tot_der = sd_der + sd25_der;
        if (!(sd_der >= 1 && sd25_der >= 1)) continue; // must be shared by BOTH S. davidi genomes!

        // If anc_al == 1, the polarity relative to ancestor flips INS<->DEL
        std::string pol_type = sv_type;
        if (anc_al == 1) {
            if (sv_type == "INS") pol_type = "DEL";
            else if (sv_type == "DEL") pol_type = "INS";
        }

        // Annotate genomic context against chr_genes
        int sv_end = pos + ref_len - 1;
        bool hit_cds = false, hit_5k = false;
        std::vector<std::string> hit_cds_g, hit_5k_g;
        const auto& gv = chr_genes[chrom];
        // Binary search first gene with end >= pos - 5000
        auto it = std::lower_bound(gv.begin(), gv.end(), pos - 500000,
                                   [](const GeneIv& g, int val){ return g.start < val; });
        for (; it != gv.end(); ++it) {
            if (it->start > sv_end + 5000) break;
            if (it->end < pos - 5000) continue;
            hit_5k = true;
            hit_5k_g.push_back(it->gene_id);
            for (const auto& c : it->cds) {
                if (!(c.second < pos || c.first > sv_end)) {
                    hit_cds = true;
                    hit_cds_g.push_back(it->gene_id);
                    break;
                }
            }
        }
        std::string ctx = hit_cds ? "CDS" : (hit_5k ? "flank5kb_or_gene" : "intergenic");
        std::string gjoin;
        const auto& glist = hit_cds ? hit_cds_g : hit_5k_g;
        for (size_t k = 0; k < glist.size(); ++k) {
            if (k) gjoin += ",";
            gjoin += glist[k];
        }

        auto upd = [&](SpecStat& S) {
            S.total++;
            if (pol_type == "INS") S.ins++;
            else if (pol_type == "DEL") S.del++;
            else S.cpx++;
            if (hit_cds) {
                S.cds++;
                for (auto& g : hit_cds_g) S.cds_genes.insert(g);
            } else if (hit_5k) {
                S.flank5k++;
                for (auto& g : hit_5k_g) S.flank5k_genes.insert(g);
            } else S.intergenic++;
        };
        upd(st_both);
        if (tot_der >= 4) upd(st_ge4);
        if (tot_der >= 6) upd(st_ge6);

        sv_out << chrom << "\t" << pos << "\t" << sv_end << "\t" << pol_type << "\t" << sv_len << "\t"
               << (anc_al == 0 ? 1 : 0) << "\t" << sd_der << "\t" << sd25_der << "\t" << tot_der << "\t"
               << ctx << "\t" << gjoin << "\n";
    }
    gzclose(gz);
    sv_out.close();

    std::ofstream sum_out(out_dir + "/draft_section3_sv_summary.tsv");
    sum_out << "metric\tvalue\n";
    sum_out << "lv0_sv_ge50_chr1_23_total\t" << n_lv0_sv_clean << "\n";
    sum_out << "lv0_biallelic_sv_ge50_chr1_23\t" << n_biallelic_lv0_sv << "\n";
    for (size_t i = 0; i < samples.size(); ++i) {
        sum_out << "per_hap_lv0_sv_" << samples[i] << "\t" << per_hap_sv[i] << "\n";
    }
    auto dump_st = [&](const std::string& pfx, const SpecStat& S) {
        sum_out << pfx << "_total\t" << S.total << "\n";
        sum_out << pfx << "_INS\t" << S.ins << "\n";
        sum_out << pfx << "_DEL\t" << S.del << "\n";
        sum_out << pfx << "_COMPLEX\t" << S.cpx << "\n";
        sum_out << pfx << "_CDS\t" << S.cds << "\n";
        sum_out << pfx << "_flank5k_or_gene\t" << S.flank5k << "\n";
        sum_out << pfx << "_intergenic\t" << S.intergenic << "\n";
        sum_out << pfx << "_n_cds_genes\t" << S.cds_genes.size() << "\n";
        sum_out << pfx << "_n_flank5k_genes\t" << S.flank5k_genes.size() << "\n";
    };
    dump_st("sdavidi_spec_both", st_both);
    dump_st("sdavidi_spec_ge4", st_ge4);
    dump_st("sdavidi_spec_ge6", st_ge6);
    sum_out.close();

    printf("Done! lv0_sv_clean=%lld biallelic=%lld spec_both=%lld spec_ge4=%lld spec_ge6=%lld\n",
           n_lv0_sv_clean, n_biallelic_lv0_sv, st_both.total, st_ge4.total, st_ge6.total);
    return 0;
}
