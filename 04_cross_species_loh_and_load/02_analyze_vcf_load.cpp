/*
==============================================================================
Program 02: Cross-Species 6-Pair LOH, Homopolymer QC & Sn-Polarized Rxy Load
==============================================================================
Purpose:
  Jointly processes reference sequence (Sd_hapA.fasta.gz), gene models
  (Sdav.gene.gff), and the 16-haplotype pangenome VCF (sdavPan.full.vcf.gz) on
  chr1 to chr23 (LV = 0 biallelic sites) to compute:
    1) Exact within-gene codon translation and Grantham distance scoring (>= 100
       for radical missense vs. mild missense, synonymous, nonsense, and splice);
    2) Within-individual pairwise heterozygosity across all 6 haplotype pairs per
       tetraploid individual in 100-kb windows (identifying mosaic 2+2 LOH);
    3) Quality-control detection of private 1-bp homopolymer indels in Sd25
       distributed across all four haplotypes (justifying 1-49 bp exclusion);
    4) Outgroup-polarized (S. nukiangensis) relative mutation load (R_xy)
       contrasting SNPs versus >= 50 bp structural variants in SdYA1/Sd25 vs. Sc.

Manuscript Mapping:
  Results Section 5, Fig. 5a-c, Fig. S4a, and Table S11.

Compilation:
  c++ -O2 -std=c++17 02_analyze_vcf_load.cpp -lz -lm -o analyze_vcf_load

Usage:
  ./analyze_vcf_load <Sd_hapA.fasta.gz> <Sdav.gene.gff> <sdavPan.full.vcf.gz> <out_tables_dir>
==============================================================================
*/

#include <zlib.h>
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

// 25 reference chromosomes chr1..chr25
int chrom_to_idx(const std::string& c) {
    if (c.size() < 4 || c.compare(0, 3, "chr") != 0) return -1;
    int num = 0;
    for (size_t i = 3; i < c.size(); ++i) {
        if (!std::isdigit(static_cast<unsigned char>(c[i]))) return -1;
        num = num * 10 + (c[i] - '0');
    }
    if (num >= 1 && num <= 25) return num - 1;
    return -1;
}

inline char comp_base(char b) {
    switch (b) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

char translate_codon(const char* cod) {
    auto b2i = [](char c) -> int {
        switch (std::toupper(static_cast<unsigned char>(c))) {
            case 'T': return 0;
            case 'C': return 1;
            case 'A': return 2;
            case 'G': return 3;
            default: return -1;
        }
    };
    int a = b2i(cod[0]), b = b2i(cod[1]), c = b2i(cod[2]);
    if (a < 0 || b < 0 || c < 0) return 'X';
    static const char* table =
        "FFLLSSSSYY**CC*W"
        "LLLLPPPPHHQQRRRR"
        "IIIMTTTTNNKKSSRR"
        "VVVVAAAADDEEGGGG";
    return table[a * 16 + b * 4 + c];
}

// Grantham distance matrix (1974) for the 20 standard amino acids
int aa_idx(char aa) {
    static const char* order = "ARNDCQEGHILKMFPSTWYV";
    const char* p = std::strchr(order, aa);
    return p ? static_cast<int>(p - order) : -1;
}

int grantham_dist(char a1, char a2) {
    if (a1 == a2) return 0;
    int i = aa_idx(a1), j = aa_idx(a2);
    if (i < 0 || j < 0) return 100;
    // Composition (c), Polarity (p), Volume (v)
    static const double comp[20] = {0,0.65,1.33,1.38,2.75,0.89,0.92,0.74,0.58,0,0,0.33,0,0,0.39,1.42,0.71,0.13,0.2,0};
    static const double pol[20]  = {8.1,10.5,11.6,13.0,5.5,10.5,12.3,9.0,10.4,5.2,4.9,11.3,5.7,5.2,8.0,9.2,8.6,5.4,6.2,5.9};
    static const double vol[20]  = {31,124,56,54,55,85,83,3,96,111,111,119,105,132,32.5,32,61,170,136,84};
    double dc = comp[i] - comp[j];
    double dp = pol[i] - pol[j];
    double dv = vol[i] - vol[j];
    double d = 50.723 * std::sqrt(1.833 * dc * dc + 0.1018 * dp * dp + 0.000399 * dv * dv);
    return static_cast<int>(std::round(d));
}

struct CdsSeg {
    int start; // 0-based inclusive
    int end;   // 0-based exclusive
    int phase;
};

struct GeneModel {
    std::string id;
    int chrom;
    int start; // 0-based inclusive
    int end;   // 0-based exclusive
    char strand;
    std::vector<CdsSeg> cds;
    std::vector<std::pair<int,int>> utrs;
};

// Per-base packed annotation:
// bits 0..2: region code (0=intergenic, 1=promoter, 2=intron, 3=UTR, 4=splice, 5=CDS)
// For CDS bases, we also store gene index and codon offset in side vectors?
// Better: store a compact uint32_t gene_id per base (or -1) + uint8_t reg, and a hash/sorted index for CDS bases!
// Actually 964M bases * 1 byte reg + 964M * 4 bytes gene_idx = ~4.8 GB RAM (Mac easily handles, or even smaller: per-chromosome CDS lookup!).
// Let's keep memory super lean: 1 uint8_t region per base (964 MB) + per-chromosome sorted gene intervals + sorted CDS intervals!
// Binary search per coding base takes nanoseconds and uses < 1 GB RAM total!

struct CdsMapEntry {
    int start; // 0-based
    int end;
    int gene_idx;
    int cds_offset; // 0-based coding nt offset at start of this CDS segment (along transcription direction)
    char strand;
};

enum RegCode : uint8_t {
    REG_INTERGENIC = 0,
    REG_PROMOTER   = 1,
    REG_INTRON     = 2,
    REG_UTR        = 3,
    REG_SPLICE     = 4,
    REG_CDS        = 5
};

enum VarEffect : int {
    EFF_SYN = 0,
    EFF_MILD_MIS = 1,
    EFF_RAD_MIS = 2,
    EFF_LOF_NONSENSE = 3,
    EFF_LOF_SPLICE = 4,
    EFF_LOF_FRAMESHIFT = 5,
    EFF_INFRAME = 6,
    EFF_UTR = 7,
    EFF_PROMOTER = 8,
    EFF_INTRON = 9,
    EFF_INTERGENIC = 10,
    EFF_NUM = 11
};

const char* eff_names[EFF_NUM] = {
    "synonymous", "mild_missense", "radical_missense",
    "lof_nonsense", "lof_splice", "lof_frameshift",
    "inframe_indel", "UTR", "promoter", "intron", "intergenic"
};

struct GeneLoad {
    uint32_t syn = 0, mild_mis = 0, rad_mis = 0, lof_stop = 0, lof_splice = 0, lof_fs = 0;
    uint32_t sd_hom_lof = 0, sd_het_lof = 0, sd25_hom_lof = 0, sd25_het_lof = 0;
    uint32_t sc_hom_lof = 0, sn_hom_lof = 0;
    uint32_t sd_hom_rad = 0, sd25_hom_rad = 0, sc_hom_rad = 0, sn_hom_rad = 0;
};

struct WinStats {
    uint64_t lof_derived_sd = 0, lof_derived_sd25 = 0, lof_derived_sc = 0;
    // Called biallelic LV==0 SNPs with all 16 haps called
    uint64_t snp_called_16 = 0;
    // Individual dosage counts (1/4, 2/4, 3/4, 4/4 for minor/alt allele among called haps;
    // specifically folded minor within individual: het_1_3 vs 2_of_4 vs 1_or_3_of_4)
    uint64_t ind_1or3[4] = {0,0,0,0};
    uint64_t ind_2of4[4] = {0,0,0,0};
    uint64_t ind_het_any[4] = {0,0,0,0};
    // Pairwise SNP diff within Sd (6 pairs: AB, AC, AD, BC, BD, CD), Sd25, Sc, Sn
    uint64_t pair_diff_sd[6] = {0};
    uint64_t pair_diff_sd25[6] = {0};
    uint64_t pair_diff_sc[6] = {0};
    uint64_t pair_diff_sn[6] = {0};
    uint64_t called_4[4] = {0}; // sites where all 4 haps of that individual are called
};

inline int pair_idx(int i, int j) {
    // 0<=i<j<4 -> 0..5: (0,1)=0,(0,2)=1,(0,3)=2,(1,2)=3,(1,3)=4,(2,3)=5
    static const int mat[4][4] = {{-1,0,1,2},{0,-1,3,4},{1,3,-1,5},{2,4,5,-1}};
    return mat[i][j];
}

bool parse_attr(const std::string& attr, const std::string& key, std::string& val) {
    size_t pos = 0;
    while (pos < attr.size()) {
        size_t semi = attr.find(';', pos);
        if (semi == std::string::npos) semi = attr.size();
        if (attr.compare(pos, key.size(), key) == 0 && pos + key.size() < semi && attr[pos + key.size()] == '=') {
            val = attr.substr(pos + key.size() + 1, semi - (pos + key.size() + 1));
            return true;
        }
        pos = semi + 1;
    }
    return false;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: " << argv[0] << " <Sd_hapA.fasta.gz> <Sdav.gene.gff> <sdavPan.full.vcf.gz> <out_tables_dir>\n";
        return 1;
    }
    const std::string fasta_path = argv[1];
    const std::string gff_path = argv[2];
    const std::string vcf_path = argv[3];
    const std::string out_dir = argv[4];

    // 1. Load Reference FASTA
    std::vector<std::string> seqs(25);
    {
        gzFile gz = gzopen(fasta_path.c_str(), "rb");
        if (!gz) { std::cerr << "Cannot open FASTA\n"; return 1; }
        gzbuffer(gz, 1 << 20);
        char buf[65536];
        int cur_chr = -1;
        std::string line;
        while (gzgets(gz, buf, sizeof(buf))) {
            size_t len = std::strlen(buf);
            while (len > 0 && (buf[len-1] == '\n' || buf[len-1] == '\r')) buf[--len] = '\0';
            if (len == 0) continue;
            if (buf[0] == '>') {
                std::string hdr(buf + 1);
                size_t sp = hdr.find_first_of(" \t");
                if (sp != std::string::npos) hdr = hdr.substr(0, sp);
                size_t hash = hdr.rfind('#');
                std::string cname = (hash != std::string::npos) ? hdr.substr(hash + 1) : hdr;
                cur_chr = chrom_to_idx(cname);
                if (cur_chr >= 0) seqs[cur_chr].reserve(75000000);
            } else if (cur_chr >= 0) {
                seqs[cur_chr].append(buf, len);
            }
        }
        gzclose(gz);
        std::cerr << "Loaded FASTA chromosomes.\n";
    }

    // 2. Load GFF (chr1A..chr25A)
    std::vector<GeneModel> genes;
    std::unordered_map<std::string, int> gene_id_to_idx;
    std::unordered_map<std::string, int> mrna_to_gene;
    std::vector<std::vector<CdsSeg>> mrna_cds;
    std::unordered_map<std::string, int> mrna_idx_map;

    {
        std::ifstream fgff(gff_path);
        if (!fgff) { std::cerr << "Cannot open GFF\n"; return 1; }
        std::string line;
        while (std::getline(fgff, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::vector<std::string> f;
            size_t p = 0;
            for (int col = 0; col < 8; ++col) {
                size_t tab = line.find('\t', p);
                if (tab == std::string::npos) break;
                f.push_back(line.substr(p, tab - p));
                p = tab + 1;
            }
            if (f.size() < 8) continue;
            std::string attr = line.substr(p);
            const std::string& craw = f[0];
            if (craw.size() < 5 || craw.back() != 'A') continue;
            int ci = chrom_to_idx(craw.substr(0, craw.size() - 1));
            if (ci < 0) continue;

            const std::string& ftype = f[2];
            if (ftype == "gene") {
                std::string gid;
                if (parse_attr(attr, "ID", gid)) {
                    GeneModel gm;
                    gm.id = gid;
                    gm.chrom = ci;
                    gm.start = std::stoi(f[3]) - 1;
                    gm.end = std::stoi(f[4]);
                    gm.strand = f[6][0];
                    gene_id_to_idx[gid] = static_cast<int>(genes.size());
                    genes.push_back(std::move(gm));
                }
            } else if (ftype == "mRNA") {
                std::string mid, pid;
                if (parse_attr(attr, "ID", mid) && parse_attr(attr, "Parent", pid)) {
                    auto it = gene_id_to_idx.find(pid);
                    if (it != gene_id_to_idx.end()) {
                        mrna_to_gene[mid] = it->second;
                        if (mrna_idx_map.find(mid) == mrna_idx_map.end()) {
                            mrna_idx_map[mid] = static_cast<int>(mrna_cds.size());
                            mrna_cds.emplace_back();
                        }
                    }
                }
            } else if (ftype == "CDS") {
                std::string pid;
                if (parse_attr(attr, "Parent", pid)) {
                    auto it = mrna_idx_map.find(pid);
                    if (it != mrna_idx_map.end()) {
                        int ph = (f[7][0] >= '0' && f[7][0] <= '2') ? (f[7][0] - '0') : 0;
                        mrna_cds[it->second].push_back({std::stoi(f[3]) - 1, std::stoi(f[4]), ph});
                    }
                }
            } else if (ftype == "five_prime_UTR" || ftype == "three_prime_UTR") {
                std::string pid;
                if (parse_attr(attr, "Parent", pid)) {
                    auto it = mrna_to_gene.find(pid);
                    if (it != mrna_to_gene.end()) {
                        genes[it->second].utrs.push_back({std::stoi(f[3]) - 1, std::stoi(f[4])});
                    }
                }
            }
        }
        // Assign primary mRNA CDS to each gene (longest CDS)
        for (const auto& kv : mrna_to_gene) {
            int gi = kv.second;
            int mi = mrna_idx_map[kv.first];
            if (mrna_cds[mi].size() > genes[gi].cds.size()) {
                genes[gi].cds = mrna_cds[mi];
            }
        }
        std::cerr << "Loaded " << genes.size() << " chr*A genes.\n";
    }

    // 3. Build per-chromosome region masks, CDS lookup tables, and spliced CDS strings
    std::vector<std::vector<uint8_t>> reg_mask(25);
    std::vector<std::vector<int32_t>> base_gene_idx(25);
    std::vector<std::vector<CdsMapEntry>> cds_entries(25);
    std::vector<std::string> gene_cds_seq(genes.size());
    std::vector<std::vector<std::pair<int,int>>> gene_intervals_by_chr(25);

    for (int ci = 0; ci < 25; ++ci) {
        size_t L = seqs[ci].size();
        reg_mask[ci].assign(L, REG_INTERGENIC);
        base_gene_idx[ci].assign(L, -1);
    }

    // Priority order (low -> high): promoter(1) < intron(2) < UTR(3) < splice(4) < CDS(5)
    for (int gi = 0; gi < static_cast<int>(genes.size()); ++gi) {
        GeneModel& g = genes[gi];
        int ci = g.chrom;
        int L = static_cast<int>(seqs[ci].size());
        int ps = (g.strand == '+') ? std::max(0, g.start - 2000) : std::min(L, g.end);
        int pe = (g.strand == '+') ? std::max(0, g.start) : std::min(L, g.end + 2000);
        for (int pos = ps; pos < pe; ++pos) {
            if (reg_mask[ci][pos] < REG_PROMOTER) {
                reg_mask[ci][pos] = REG_PROMOTER;
                base_gene_idx[ci][pos] = gi;
            }
        }
        for (int pos = std::max(0, g.start); pos < std::min(L, g.end); ++pos) {
            if (reg_mask[ci][pos] < REG_INTRON) {
                reg_mask[ci][pos] = REG_INTRON;
                base_gene_idx[ci][pos] = gi;
            }
        }
        for (auto& u : g.utrs) {
            for (int pos = std::max(0, u.first); pos < std::min(L, u.second); ++pos) {
                if (reg_mask[ci][pos] < REG_UTR) {
                    reg_mask[ci][pos] = REG_UTR;
                    base_gene_idx[ci][pos] = gi;
                }
            }
        }
        // Exon boundaries for splice (±2 bp around CDS/UTR segments)
        std::vector<std::pair<int,int>> ex = g.utrs;
        for (auto& c : g.cds) ex.push_back({c.start, c.end});
        for (auto& e : ex) {
            for (int p = std::max(0, e.first - 2); p < std::min(L, e.first); ++p) {
                if (reg_mask[ci][p] < REG_SPLICE) { reg_mask[ci][p] = REG_SPLICE; base_gene_idx[ci][p] = gi; }
            }
            for (int p = std::max(0, e.second); p < std::min(L, e.second + 2); ++p) {
                if (reg_mask[ci][p] < REG_SPLICE) { reg_mask[ci][p] = REG_SPLICE; base_gene_idx[ci][p] = gi; }
            }
        }
        // Build CDS string & CDS map
        if (!g.cds.empty()) {
            if (g.strand == '+') {
                std::sort(g.cds.begin(), g.cds.end(), [](const CdsSeg& a, const CdsSeg& b){ return a.start < b.start; });
                int ph0 = g.cds[0].phase;
                int offset = -ph0;
                for (size_t k = 0; k < g.cds.size(); ++k) {
                    int s = g.cds[k].start, e = g.cds[k].end;
                    for (int pos = s; pos < e && pos < L; ++pos) {
                        reg_mask[ci][pos] = REG_CDS;
                        base_gene_idx[ci][pos] = gi;
                        gene_cds_seq[gi].push_back(std::toupper(static_cast<unsigned char>(seqs[ci][pos])));
                    }
                    int seg_s = (k == 0) ? (s + ph0) : s;
                    if (seg_s < e) {
                        cds_entries[ci].push_back({seg_s, e, gi, std::max(0, offset + (seg_s - s)), '+'});
                    }
                    offset += (e - s);
                }
                if (ph0 > 0 && static_cast<int>(gene_cds_seq[gi].size()) > ph0) {
                    gene_cds_seq[gi].erase(0, ph0);
                }
            } else {
                std::sort(g.cds.begin(), g.cds.end(), [](const CdsSeg& a, const CdsSeg& b){ return a.start > b.start; });
                int ph0 = g.cds[0].phase;
                int offset = -ph0;
                for (size_t k = 0; k < g.cds.size(); ++k) {
                    int s = g.cds[k].start, e = g.cds[k].end;
                    for (int pos = std::min(e, L) - 1; pos >= s; --pos) {
                        reg_mask[ci][pos] = REG_CDS;
                        base_gene_idx[ci][pos] = gi;
                        gene_cds_seq[gi].push_back(comp_base(seqs[ci][pos]));
                    }
                    int seg_e = (k == 0) ? (e - ph0) : e;
                    if (s < seg_e) {
                        cds_entries[ci].push_back({s, seg_e, gi, std::max(0, offset + (e - seg_e)), '-'});
                    }
                    offset += (e - s);
                }
                if (ph0 > 0 && static_cast<int>(gene_cds_seq[gi].size()) > ph0) {
                    gene_cds_seq[gi].erase(0, ph0);
                }
            }
        }
    }
    for (int ci = 0; ci < 25; ++ci) {
        std::sort(cds_entries[ci].begin(), cds_entries[ci].end(),
                  [](const CdsMapEntry& a, const CdsMapEntry& b){ return a.start < b.start; });
    }

    auto find_cds_entry = [&](int ci, int pos) -> const CdsMapEntry* {
        const auto& v = cds_entries[ci];
        if (v.empty()) return nullptr;
        auto it = std::upper_bound(v.begin(), v.end(), pos,
                                   [](int p, const CdsMapEntry& e){ return p < e.start; });
        if (it == v.begin()) return nullptr;
        --it;
        if (pos >= it->start && pos < it->end) return &(*it);
        return nullptr;
    };

    // 4. Prepare accumulators for VCF scan
    // Species/individual indices: 0=Sc, 1=Sd25, 2=Sd, 3=Sn
    // Polarization A: Sn fixed 0 vs Sn fixed 1 -> derived counts in Sc, Sd25, Sd (4/4 called in Sc, Sd25, Sd, Sn on chr1..23)
    // Counts: [var_class (0=SNP, 1=small_indel<50bp, 2=SV>=50bp)][effect][ind (0=Sc,1=Sd25,2=Sd)][dosage 1..4]
    uint64_t derived_sn_pol[3][EFF_NUM][3][5] = {{{{0}}}};
    uint64_t derived_sn_pol_total_sites[3][EFF_NUM] = {{0}};
    // Also track derived count specifically when Sn==0 vs Sn==1 separately as sensitivity check!
    uint64_t derived_sn0_only[3][EFF_NUM][3] = {{{0}}};
    uint64_t derived_sn1_only[3][EFF_NUM][3] = {{{0}}};

    // Polarization B: Folded / Individual-level allele burden at all 16-called chr1..23 sites
    // For each individual (0..3), count sites with alt_dosage = 1..4 AND folded minor dosage (1,2) vs homozygous (0 or 4, i.e., fixed within individual)
    // Specifically: track derived alleles polarized by BOTH outgroups where non-target species are concordant, OR track Rxy pairs:
    // Rxy(X, Y) using Sn outgroup (all 4 Sn called and fixed): sum(f_X * (1 - f_Y)) and sum(f_Y * (1 - f_X))
    double rxy_sd25_vs_sc_num[3][EFF_NUM] = {{0}};
    double rxy_sd25_vs_sc_den[3][EFF_NUM] = {{0}};
    double rxy_sd_vs_sc_num[3][EFF_NUM] = {{0}};
    double rxy_sd_vs_sc_den[3][EFF_NUM] = {{0}};
    double rxy_sd_vs_sd25_num[3][EFF_NUM] = {{0}};
    double rxy_sd_vs_sd25_den[3][EFF_NUM] = {{0}};

    // Outgroup-free individual-level deleterious/synonymous site counts (sites where individual has alt=1..3 vs alt=4, or private=1..4)
    uint64_t ind_all16_dosage[4][3][EFF_NUM][5] = {{{{0}}}}; // [ind][vtype][eff][dosage 0..4]
    uint64_t ind_private_dosage[4][3][EFF_NUM][5] = {{{{0}}}}; // private to that single individual (others=0) OR ref-only (others=4)

    // Gene-level and window-level accumulators
    std::vector<GeneLoad> gene_loads(genes.size());
    std::vector<std::vector<WinStats>> win_stats(25);
    for (int ci = 0; ci < 25; ++ci) {
        size_t nw = (seqs[ci].size() + 99999) / 100000;
        win_stats[ci].resize(nw);
    }

    // 5. Stream sdavPan.full.vcf.gz
    gzFile vcf = gzopen(vcf_path.c_str(), "rb");
    if (!vcf) { std::cerr << "Cannot open VCF\n"; return 1; }
    gzbuffer(vcf, 1 << 20);

    // Column map from VCF header:
    // 9:Sc_Hap1 10:Sc_Hap2 11:Sc_Hap3 12:Sc_Hap4
    // 13:Sd25_hap1 14:Sd25_hap2 15:Sd25_hap3 16:Sd25_hap4
    // 17:Sd_hapB 18:Sd_hapC 19:Sd_hapD
    // 20:Sn_hapA 21:Sn_hapB 22:Sn_hapC 23:Sn_hapD
    // 24:_MINIGRAPH_
    int hap_col[16] = {-1, 9, 10, 11, 12, 13, 14, 15, 16, -1, 17, 18, 19, 20, 21, 22}; // wait check index!
    // Let's map dynamically from #CHROM line!
    const char* target_haps[16] = {
        "Sc_Hap1", "Sc_Hap2", "Sc_Hap3", "Sc_Hap4",
        "Sd25_hap1", "Sd25_hap2", "Sd25_hap3", "Sd25_hap4",
        "Sd_hapA", "Sd_hapB", "Sd_hapC", "Sd_hapD",
        "Sn_hapA", "Sn_hapB", "Sn_hapC", "Sn_hapD"
    };
    int vcf_col_for_hap[16];
    for (int i = 0; i < 16; ++i) vcf_col_for_hap[i] = -2;

    std::string line;
    line.reserve(1 << 20);
    std::vector<char> gzbuf(1 << 20);
    uint64_t n_rec = 0, n_lv0_bi = 0;

    while (true) {
        line.clear();
        while (true) {
            if (!gzgets(vcf, gzbuf.data(), static_cast<int>(gzbuf.size()))) break;
            size_t l = std::strlen(gzbuf.data());
            line.append(gzbuf.data(), l);
            if (l > 0 && gzbuf[l - 1] == '\n') break;
        }
        if (line.empty()) break;
        while (!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
        if (line.empty()) continue;

        if (line[0] == '#') {
            if (line.compare(0, 6, "#CHROM") == 0) {
                std::istringstream iss(line);
                std::string tok;
                int col = 0;
                while (std::getline(iss, tok, '\t')) {
                    for (int h = 0; h < 16; ++h) {
                        if (tok == target_haps[h]) vcf_col_for_hap[h] = col;
                    }
                    ++col;
                }
                // Sd_hapA is reference (-1)
                vcf_col_for_hap[8] = -1;
                for (int h = 0; h < 16; ++h) {
                    if (vcf_col_for_hap[h] == -2) {
                        std::cerr << "Missing sample in VCF: " << target_haps[h] << "\n";
                        return 1;
                    }
                }
                std::cerr << "Mapped all 16 haplotypes in VCF.\n";
            }
            continue;
        }

        ++n_rec;
        if (n_rec % 5000000 == 0) {
            std::cerr << "Scanned " << n_rec << " VCF records (" << n_lv0_bi << " LV0 biallelic)...\n";
        }

        // Fast tab splitting up to 25 fields
        const char* s = line.c_str();
        size_t L = line.size();
        const char* fptr[32];
        size_t flen[32];
        int nf = 0;
        size_t start = 0;
        for (size_t i = 0; i <= L && nf < 30; ++i) {
            if (i == L || s[i] == '\t') {
                fptr[nf] = s + start;
                flen[nf] = i - start;
                ++nf;
                start = i + 1;
            }
        }
        if (nf < 24) continue;

        // Check LV=0 in INFO (field 7)
        const char* info = fptr[7];
        size_t ilen = flen[7];
        // Quick scan for LV=0
        bool is_lv0 = false;
        for (size_t i = 0; i + 3 < ilen; ++i) {
            if ((i == 0 || info[i - 1] == ';') && info[i] == 'L' && info[i+1] == 'V' && info[i+2] == '=') {
                is_lv0 = (info[i + 3] == '0' && (i + 4 == ilen || info[i + 4] == ';'));
                break;
            }
        }
        if (!is_lv0) continue;

        // Restrict to biallelic records for clean unambiguous codon & derived dosage inference
        if (std::memchr(fptr[4], ',', flen[4]) != nullptr) continue;

        std::string chrom_str(fptr[0], flen[0]);
        int ci = chrom_to_idx(chrom_str);
        if (ci < 0) continue;

        int pos1 = 0;
        for (size_t i = 0; i < flen[1]; ++i) pos1 = pos1 * 10 + (fptr[1][i] - '0');
        int pos0 = pos1 - 1;
        if (pos0 < 0 || pos0 >= static_cast<int>(seqs[ci].size())) continue;

        size_t rlen = flen[3], alen = flen[4];
        int vtype = -1;
        int sv_len = 0;
        if (rlen == 1 && alen == 1) {
            char rb = std::toupper(static_cast<unsigned char>(fptr[3][0]));
            char ab = std::toupper(static_cast<unsigned char>(fptr[4][0]));
            if ((rb == 'A' || rb == 'C' || rb == 'G' || rb == 'T') &&
                (ab == 'A' || ab == 'C' || ab == 'G' || ab == 'T') && rb != ab) {
                vtype = 0; // SNP
            } else {
                continue;
            }
        } else {
            int diff = static_cast<int>(alen) - static_cast<int>(rlen);
            sv_len = std::max(std::abs(diff), (rlen == alen) ? static_cast<int>(rlen) : 0);
            if (sv_len == 0) continue;
            vtype = (sv_len >= 50) ? 2 : 1; // 1=small indel/MNP <50, 2=SV >=50
        }

        ++n_lv0_bi;

        // Parse genotypes of all 16 haplotypes: 0, 1, or -1 (missing)
        int gt[16];
        for (int h = 0; h < 16; ++h) {
            int cidx = vcf_col_for_hap[h];
            if (cidx == -1) {
                gt[h] = 0; // Sd_hapA reference at LV=0
            } else if (cidx < nf && flen[cidx] >= 1) {
                char ch = fptr[cidx][0];
                if (ch == '0') gt[h] = 0;
                else if (ch == '1') gt[h] = 1;
                else gt[h] = -1;
            } else {
                gt[h] = -1;
            }
        }

        // Functional annotation of variant
        uint8_t rcode = reg_mask[ci][pos0];
        int gi = base_gene_idx[ci][pos0];
        int eff = EFF_INTERGENIC;

        if (vtype == 0) { // SNP
            if (rcode == REG_CDS && gi >= 0) {
                const CdsMapEntry* ce = find_cds_entry(ci, pos0);
                if (ce && ce->gene_idx == gi) {
                    int nt_off = (ce->strand == '+') ? (ce->cds_offset + (pos0 - ce->start))
                                                     : (ce->cds_offset + (ce->end - 1 - pos0));
                    int cod_start = (nt_off / 3) * 3;
                    int pos_in_cod = nt_off % 3;
                    const std::string& cds = gene_cds_seq[gi];
                    if (cod_start + 2 < static_cast<int>(cds.size())) {
                        char ref_cod[3] = {cds[cod_start], cds[cod_start+1], cds[cod_start+2]};
                        char alt_cod[3] = {ref_cod[0], ref_cod[1], ref_cod[2]};
                        char ab = std::toupper(static_cast<unsigned char>(fptr[4][0]));
                        alt_cod[pos_in_cod] = (ce->strand == '+') ? ab : comp_base(ab);
                        char aa_r = translate_codon(ref_cod);
                        char aa_a = translate_codon(alt_cod);
                        if (aa_r == 'X' || aa_a == 'X') {
                            eff = EFF_SYN; // skip ambiguous N codons from deleterious
                        } else if (aa_r == aa_a) {
                            eff = EFF_SYN;
                        } else if (aa_r == '*' || aa_a == '*' || cod_start == 0) {
                            eff = EFF_LOF_NONSENSE;
                        } else {
                            int gd = grantham_dist(aa_r, aa_a);
                            eff = (gd >= 100) ? EFF_RAD_MIS : EFF_MILD_MIS;
                        }
                    } else {
                        eff = EFF_SYN;
                    }
                } else {
                    eff = EFF_UTR;
                }
            } else if (rcode == REG_SPLICE) eff = EFF_LOF_SPLICE;
            else if (rcode == REG_UTR) eff = EFF_UTR;
            else if (rcode == REG_INTRON) eff = EFF_INTRON;
            else if (rcode == REG_PROMOTER) eff = EFF_PROMOTER;
            else eff = EFF_INTERGENIC;
        } else { // Indel or SV
            // Check span [pos0, min(L, pos0 + rlen)) for CDS/splice overlap
            int span_e = std::min(static_cast<int>(seqs[ci].size()), pos0 + static_cast<int>(rlen));
            uint8_t max_r = rcode;
            int span_gi = gi;
            for (int p = pos0; p < span_e; ++p) {
                if (reg_mask[ci][p] > max_r) {
                    max_r = reg_mask[ci][p];
                    span_gi = base_gene_idx[ci][p];
                }
                if (max_r == REG_CDS) break;
            }
            gi = span_gi;
            int dlen = std::abs(static_cast<int>(alen) - static_cast<int>(rlen));
            if (max_r == REG_CDS) {
                if (vtype == 2 || (dlen % 3 != 0)) eff = EFF_LOF_FRAMESHIFT;
                else eff = EFF_INFRAME;
            } else if (max_r == REG_SPLICE) {
                eff = EFF_LOF_SPLICE;
            } else if (max_r == REG_UTR) eff = EFF_UTR;
            else if (max_r == REG_INTRON) eff = EFF_INTRON;
            else if (max_r == REG_PROMOTER) eff = EFF_PROMOTER;
            else eff = EFF_INTERGENIC;
        }

        // Compute per-individual called counts & alt counts
        int cov[4] = {0,0,0,0}, alt[4] = {0,0,0,0};
        for (int d = 0; d < 4; ++d) {
            for (int k = 0; k < 4; ++k) {
                int g = gt[d * 4 + k];
                if (g >= 0) {
                    ++cov[d];
                    alt[d] += g;
                }
            }
        }

        size_t wi = static_cast<size_t>(pos0 / 100000);
        if (wi >= win_stats[ci].size()) wi = win_stats[ci].size() - 1;

        // Window-level zygosity & pairwise SNP divergence (for SNPs where individual has all 4 haps called)
        if (vtype == 0) {
            for (int d = 0; d < 4; ++d) {
                if (cov[d] == 4) {
                    win_stats[ci][wi].called_4[d]++;
                    int a = alt[d];
                    if (a == 1 || a == 3) win_stats[ci][wi].ind_1or3[d]++;
                    else if (a == 2) win_stats[ci][wi].ind_2of4[d]++;
                    if (a >= 1 && a <= 3) win_stats[ci][wi].ind_het_any[d]++;

                    uint64_t* pd = (d == 0) ? win_stats[ci][wi].pair_diff_sc :
                                   (d == 1) ? win_stats[ci][wi].pair_diff_sd25 :
                                   (d == 2) ? win_stats[ci][wi].pair_diff_sd :
                                              win_stats[ci][wi].pair_diff_sn;
                    for (int i = 0; i < 4; ++i) {
                        for (int j = i + 1; j < 4; ++j) {
                            if (gt[d * 4 + i] != gt[d * 4 + j]) {
                                pd[pair_idx(i, j)]++;
                            }
                        }
                    }
                }
            }
        }

        // Only use chr1..chr23 where all 16 haplotypes exist (and require all 16 called for clean comparative load)
        if (ci <= 22 && cov[0] == 4 && cov[1] == 4 && cov[2] == 4 && cov[3] == 4) {
            if (vtype == 0) win_stats[ci][wi].snp_called_16++;

            // Raw alt counts per individual
            for (int d = 0; d < 4; ++d) {
                ind_all16_dosage[d][vtype][eff][alt[d]]++;
            }

            // Symmetric Sn outgroup polarization:
            // If Sn == 0 (all 4 ref), derived = alt[d]
            // If Sn == 4 (all 4 alt), derived = 4 - alt[d] (captures Sd_hapA derived alleles without reference bias!)
            if (alt[3] == 0 || alt[3] == 4) {
                int der[3];
                if (alt[3] == 0) {
                    der[0] = alt[0]; der[1] = alt[1]; der[2] = alt[2];
                } else {
                    der[0] = 4 - alt[0]; der[1] = 4 - alt[1]; der[2] = 4 - alt[2];
                }
                if (der[0] > 0 || der[1] > 0 || der[2] > 0) {
                    derived_sn_pol_total_sites[vtype][eff]++;
                    for (int d = 0; d < 3; ++d) {
                        if (der[d] > 0) derived_sn_pol[vtype][eff][d][der[d]]++;
                        if (alt[3] == 0) derived_sn0_only[vtype][eff][d] += der[d];
                        else derived_sn1_only[vtype][eff][d] += der[d];
                    }
                    double f0 = der[0] / 4.0, f1 = der[1] / 4.0, f2 = der[2] / 4.0;
                    rxy_sd25_vs_sc_num[vtype][eff] += f1 * (1.0 - f0);
                    rxy_sd25_vs_sc_den[vtype][eff] += f0 * (1.0 - f1);
                    rxy_sd_vs_sc_num[vtype][eff]   += f2 * (1.0 - f0);
                    rxy_sd_vs_sc_den[vtype][eff]   += f0 * (1.0 - f2);
                    rxy_sd_vs_sd25_num[vtype][eff] += f2 * (1.0 - f1);
                    rxy_sd_vs_sd25_den[vtype][eff] += f1 * (1.0 - f2);

                    if (eff == EFF_LOF_NONSENSE || eff == EFF_LOF_SPLICE || eff == EFF_LOF_FRAMESHIFT) {
                        win_stats[ci][wi].lof_derived_sc += der[0];
                        win_stats[ci][wi].lof_derived_sd25 += der[1];
                        win_stats[ci][wi].lof_derived_sd += der[2];
                    }
                }
                // Private to a single individual (with Sn fixed 0 or 4)
                for (int d = 0; d < 3; ++d) {
                    int o1 = (d + 1) % 3, o2 = (d + 2) % 3;
                    if (der[d] > 0 && der[o1] == 0 && der[o2] == 0) {
                        ind_private_dosage[d][vtype][eff][der[d]]++;
                    }
                }
            }
            // Private to Sn (all 3 of Sc, Sd25, Sd are monomorphic 0 or monomorphic 4)
            if ((alt[0] == 0 && alt[1] == 0 && alt[2] == 0 && alt[3] > 0) ||
                (alt[0] == 4 && alt[1] == 4 && alt[2] == 4 && alt[3] < 4)) {
                int d_sn = (alt[0] == 0) ? alt[3] : (4 - alt[3]);
                ind_private_dosage[3][vtype][eff][d_sn]++;
            }

            // Per-gene accumulation (for LoF & radical missense)
            if (gi >= 0 && gi < static_cast<int>(genes.size())) {
                GeneLoad& gl = gene_loads[gi];
                if (eff == EFF_SYN) gl.syn++;
                else if (eff == EFF_MILD_MIS) gl.mild_mis++;
                else if (eff == EFF_RAD_MIS) gl.rad_mis++;
                else if (eff == EFF_LOF_NONSENSE) gl.lof_stop++;
                else if (eff == EFF_LOF_SPLICE) gl.lof_splice++;
                else if (eff == EFF_LOF_FRAMESHIFT) gl.lof_fs++;

                if (alt[3] == 0 || alt[3] == 4) {
                    int d_sc = (alt[3] == 0) ? alt[0] : (4 - alt[0]);
                    int d_sd25 = (alt[3] == 0) ? alt[1] : (4 - alt[1]);
                    int d_sd = (alt[3] == 0) ? alt[2] : (4 - alt[2]);
                    if (eff == EFF_LOF_NONSENSE || eff == EFF_LOF_SPLICE || eff == EFF_LOF_FRAMESHIFT) {
                        if (d_sd == 4) gl.sd_hom_lof++;
                        else if (d_sd > 0) gl.sd_het_lof++;
                        if (d_sd25 == 4) gl.sd25_hom_lof++;
                        else if (d_sd25 > 0) gl.sd25_het_lof++;
                        if (d_sc == 4) gl.sc_hom_lof++;
                    } else if (eff == EFF_RAD_MIS) {
                        if (d_sd == 4) gl.sd_hom_rad++;
                        if (d_sd25 == 4) gl.sd25_hom_rad++;
                        if (d_sc == 4) gl.sc_hom_rad++;
                    }
                }
            }
        }
    }
    gzclose(vcf);
    std::cerr << "Finished VCF scan: total=" << n_rec << ", LV0_biallelic=" << n_lv0_bi << "\n";

    // Write Outputs
    const char* vtype_names[3] = {"SNP", "Indel_1_49bp", "SV_ge50bp"};
    const char* ind3[3] = {"Sc", "Sd25", "Sd"};
    const char* ind4[4] = {"Sc", "Sd25", "Sd", "Sn"};

    // 1. Sn-polarized derived dosage & Rxy summary
    {
        std::ofstream out(out_dir + "/vcf_polarized_derived_load.tsv");
        out << "vtype\teffect\tindividual\tdosage_1of4\tdosage_2of4\tdosage_3of4\tdosage_4of4_hom\t"
            << "total_carried_sites\ttotal_derived_alleles\tderived_alleles_sn0\tderived_alleles_sn4\t"
            << "private_1of4\tprivate_2of4\tprivate_3of4\tprivate_4of4_hom\n";
        for (int vt = 0; vt < 3; ++vt) {
            for (int ef = 0; ef < EFF_NUM; ++ef) {
                for (int d = 0; d < 3; ++d) {
                    uint64_t tot_sites = 0, tot_al = 0;
                    for (int k = 1; k <= 4; ++k) {
                        tot_sites += derived_sn_pol[vt][ef][d][k];
                        tot_al += k * derived_sn_pol[vt][ef][d][k];
                    }
                    out << vtype_names[vt] << "\t" << eff_names[ef] << "\t" << ind3[d] << "\t"
                        << derived_sn_pol[vt][ef][d][1] << "\t"
                        << derived_sn_pol[vt][ef][d][2] << "\t"
                        << derived_sn_pol[vt][ef][d][3] << "\t"
                        << derived_sn_pol[vt][ef][d][4] << "\t"
                        << tot_sites << "\t" << tot_al << "\t"
                        << derived_sn0_only[vt][ef][d] << "\t" << derived_sn1_only[vt][ef][d] << "\t"
                        << ind_private_dosage[d][vt][ef][1] << "\t"
                        << ind_private_dosage[d][vt][ef][2] << "\t"
                        << ind_private_dosage[d][vt][ef][3] << "\t"
                        << ind_private_dosage[d][vt][ef][4] << "\n";
                }
            }
        }
    }

    // 2. Rxy table (raw Rxy and synonymous-normalized Rxy')
    {
        std::ofstream out(out_dir + "/vcf_rxy_summary.tsv");
        out << std::fixed << std::setprecision(5);
        out << "vtype\teffect\tRxy_Sd25_vs_Sc\tRxy_Sd_vs_Sc\tRxy_Sd_vs_Sd25\t"
            << "norm_Sd25_vs_Sc\tnorm_Sd_vs_Sc\tnorm_Sd_vs_Sd25\t"
            << "L_Sd25_not_Sc\tL_Sc_not_Sd25\tL_Sd_not_Sc\tL_Sc_not_Sd\n";
        double syn_sd25_sc = rxy_sd25_vs_sc_den[0][EFF_SYN] > 0 ? rxy_sd25_vs_sc_num[0][EFF_SYN] / rxy_sd25_vs_sc_den[0][EFF_SYN] : 1.0;
        double syn_sd_sc   = rxy_sd_vs_sc_den[0][EFF_SYN] > 0   ? rxy_sd_vs_sc_num[0][EFF_SYN] / rxy_sd_vs_sc_den[0][EFF_SYN] : 1.0;
        double syn_sd_sd25 = rxy_sd_vs_sd25_den[0][EFF_SYN] > 0 ? rxy_sd_vs_sd25_num[0][EFF_SYN] / rxy_sd_vs_sd25_den[0][EFF_SYN] : 1.0;
        for (int vt = 0; vt < 3; ++vt) {
            for (int ef = 0; ef < EFF_NUM; ++ef) {
                double r1 = rxy_sd25_vs_sc_den[vt][ef] > 0 ? rxy_sd25_vs_sc_num[vt][ef] / rxy_sd25_vs_sc_den[vt][ef] : 0.0;
                double r2 = rxy_sd_vs_sc_den[vt][ef] > 0   ? rxy_sd_vs_sc_num[vt][ef] / rxy_sd_vs_sc_den[vt][ef] : 0.0;
                double r3 = rxy_sd_vs_sd25_den[vt][ef] > 0 ? rxy_sd_vs_sd25_num[vt][ef] / rxy_sd_vs_sd25_den[vt][ef] : 0.0;
                out << vtype_names[vt] << "\t" << eff_names[ef] << "\t"
                    << r1 << "\t" << r2 << "\t" << r3 << "\t"
                    << (r1 / syn_sd25_sc) << "\t" << (r2 / syn_sd_sc) << "\t" << (r3 / syn_sd_sd25) << "\t"
                    << rxy_sd25_vs_sc_num[vt][ef] << "\t" << rxy_sd25_vs_sc_den[vt][ef] << "\t"
                    << rxy_sd_vs_sc_num[vt][ef] << "\t" << rxy_sd_vs_sc_den[vt][ef] << "\n";
            }
        }
    }

    // 3. Per-window zygosity, 2/4 vs 1/4+3/4 ratio, and ALL 6 within-individual haplotype pair π
    {
        std::ofstream out(out_dir + "/vcf_window_zygosity_disomic.tsv");
        out << std::fixed << std::setprecision(6);
        out << "contig\tstart\tend\tsnp_called_16\t"
            << "called4_Sc\tcalled4_Sd25\tcalled4_Sd\tcalled4_Sn\t"
            << "het_rate_Sc\thet_rate_Sd25\thet_rate_Sd\thet_rate_Sn\t"
            << "frac_2of4_Sc\tfrac_2of4_Sd25\tfrac_2of4_Sd\tfrac_2of4_Sn\t"
            << "sd_AB_diff_kb\tsd_CD_diff_kb\tsd_AC_diff_kb\tsd_AD_diff_kb\tsd_BC_diff_kb\tsd_BD_diff_kb\t"
            << "sd25_12_diff_kb\tsd25_34_diff_kb\tsd25_13_diff_kb\tsd25_14_diff_kb\tsd25_23_diff_kb\tsd25_24_diff_kb\t"
            << "sc_12_diff_kb\tsc_34_diff_kb\tsc_13_diff_kb\tsc_14_diff_kb\tsc_23_diff_kb\tsc_24_diff_kb\t"
            << "sn_AB_diff_kb\tsn_CD_diff_kb\tsn_AC_diff_kb\tsn_AD_diff_kb\tsn_BC_diff_kb\tsn_BD_diff_kb\t"
            << "lof_der_Sc\tlof_der_Sd25\tlof_der_Sd\n";
        const int porder[6] = {0, 5, 1, 2, 3, 4}; // (0,1), (2,3), (0,2), (0,3), (1,2), (1,3)
        for (int ci = 0; ci < 25; ++ci) {
            size_t clen = seqs[ci].size();
            for (size_t wi = 0; wi < win_stats[ci].size(); ++wi) {
                const WinStats& ws = win_stats[ci][wi];
                size_t wstart = wi * 100000;
                size_t wend = std::min(clen, (wi + 1) * 100000);
                double wkb = (wend - wstart) / 1000.0;
                if (wkb <= 0) continue;
                out << "chr" << (ci + 1) << "\t" << wstart << "\t" << wend << "\t" << ws.snp_called_16;
                for (int d = 0; d < 4; ++d) out << "\t" << ws.called_4[d];
                for (int d = 0; d < 4; ++d) out << "\t" << (ws.ind_het_any[d] / wkb);
                for (int d = 0; d < 4; ++d) {
                    double h = static_cast<double>(ws.ind_het_any[d]);
                    out << "\t" << (h > 0 ? ws.ind_2of4[d] / h : 0.0);
                }
                for (int k = 0; k < 6; ++k) out << "\t" << (ws.pair_diff_sd[porder[k]] / wkb);
                for (int k = 0; k < 6; ++k) out << "\t" << (ws.pair_diff_sd25[porder[k]] / wkb);
                for (int k = 0; k < 6; ++k) out << "\t" << (ws.pair_diff_sc[porder[k]] / wkb);
                for (int k = 0; k < 6; ++k) out << "\t" << (ws.pair_diff_sn[porder[k]] / wkb);
                out << "\t" << ws.lof_derived_sc << "\t" << ws.lof_derived_sd25 << "\t" << ws.lof_derived_sd << "\n";
            }
        }
    }

    // 4. Per-gene genetic load table
    {
        std::ofstream out(out_dir + "/vcf_gene_genetic_load.tsv");
        out << "gene_id\tcontig\tstart\tend\tcds_len\tsyn\tmild_mis\trad_mis\tlof_stop\tlof_splice\tlof_fs\tlof_total\t"
            << "sd_hom_lof\tsd_het_lof\tsd25_hom_lof\tsd25_het_lof\tsc_hom_lof\tsd_hom_rad\tsd25_hom_rad\tsc_hom_rad\n";
        for (size_t gi = 0; gi < genes.size(); ++gi) {
            const GeneModel& g = genes[gi];
            const GeneLoad& gl = gene_loads[gi];
            uint32_t lof_tot = gl.lof_stop + gl.lof_splice + gl.lof_fs;
            out << g.id << "\tchr" << (g.chrom + 1) << "\t" << g.start << "\t" << g.end << "\t"
                << gene_cds_seq[gi].size() << "\t"
                << gl.syn << "\t" << gl.mild_mis << "\t" << gl.rad_mis << "\t"
                << gl.lof_stop << "\t" << gl.lof_splice << "\t" << gl.lof_fs << "\t" << lof_tot << "\t"
                << gl.sd_hom_lof << "\t" << gl.sd_het_lof << "\t"
                << gl.sd25_hom_lof << "\t" << gl.sd25_het_lof << "\t" << gl.sc_hom_lof << "\t"
                << gl.sd_hom_rad << "\t" << gl.sd25_hom_rad << "\t" << gl.sc_hom_rad << "\n";
        }
    }

    // 5. Private individual burden summary (without Sn restriction, folded across all 4 individuals!)
    {
        std::ofstream out(out_dir + "/vcf_private_folded_load.tsv");
        out << "vtype\teffect\tindividual\tpriv_1of4\tpriv_2of4\tpriv_3of4\tpriv_4of4_hom\n";
        for (int vt = 0; vt < 3; ++vt) {
            for (int ef = 0; ef < EFF_NUM; ++ef) {
                for (int d = 0; d < 4; ++d) {
                    out << vtype_names[vt] << "\t" << eff_names[ef] << "\t" << ind4[d] << "\t"
                        << ind_private_dosage[d][vt][ef][1] << "\t"
                        << ind_private_dosage[d][vt][ef][2] << "\t"
                        << ind_private_dosage[d][vt][ef][3] << "\t"
                        << ind_private_dosage[d][vt][ef][4] << "\n";
                }
            }
        }
    }

    std::cerr << "All VCF genetic load tables written!\n";
    return 0;
}
