// Reads the parameter VALUES the transistor law uses from a model card supplied
// by the reader and writes them as params.inc. The card itself is not part of
// this repository. A digest over these values pins the law: a card in which any
// of them differs is refused. Other entries (e.g. cgidl, dvt0, a0) are fixed in the
// law itself and are not compared.
//
//   card <model card> <params.inc to write>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

// Emitted into params.inc.
static const char* USED =
    "toxe toxp epsrox wint lint xl vth0 k1 k2 dvt1 dvt2 dsub minv dvtp0 dvtp1 "
    "xj ngate ndep nsd voff nfactor eta0 vfb u0 ua ub vsat ags keta pclm pdiblc1 "
    "pdiblc2 pdiblcb drout pvag delta pscbe1 pscbe2 fprout pdits pditsd pditsl "
    "rdsw alpha0 alpha1 beta0 agidl bgidl egidl aigc bigc cigc aigsd bigsd cigsd "
    "cgdo cgdl ckappad moin voffcv jsd jswd jswgd cjd cjswd cjswgd mjswd acde "
    "cgbo aigbacc bigbacc cigbacc aigbinv bigbinv cigbinv nigbacc nigbinv eigbinv "
    "cjs cjsws cjswgs";
// The code assumes these values (junction grading and potentials). Digested only.
static const char* ASSUMED = "pbd pbs pbswd pbsws mjd mjs mjsws";

static const uint64_t EXPECTED = 0xe1a3fde4d8cf5cb7ULL;

static std::vector<std::string> words(const char* s) {
    std::istringstream in(s);
    std::vector<std::string> v;
    for (std::string w; in >> w;) v.push_back(w);
    return v;
}

static void fnv(uint64_t& h, const void* p, size_t n) {
    const unsigned char* c = static_cast<const unsigned char*>(p);
    for (size_t i = 0; i < n; i++) h = (h ^ c[i]) * 0x100000001b3ULL;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        fprintf(stderr, "usage: card <model card> <params.inc>\n");
        return 2;
    }
    std::ifstream in(argv[1]);
    if (!in.good()) {
        fprintf(stderr, "cannot read %s\n", argv[1]);
        return 2;
    }
    std::map<std::string, std::string> model[2];  // nmos, pmos
    int cur = -1;
    bool seen[2] = {false, false};
    for (std::string line; std::getline(in, line);) {
        if (!line.empty() && line[0] == '*') continue;
        for (char& c : line) c = char(tolower((unsigned char)c));
        if (line.rfind(".model", 0) == 0) {
            std::istringstream s(line);
            std::string dot, name, type;
            s >> dot >> name >> type;
            cur = type == "nmos" ? 0 : type == "pmos" ? 1 : -1;
            if (cur >= 0) {
                if (seen[cur]) {
                    fprintf(stderr, "REFUSED: two models of one polarity\n");
                    return 1;
                }
                seen[cur] = true;
            }
        }
        if (cur < 0) continue;
        // name = value pairs
        std::string t;
        for (char c : line) {
            if (c == '=') t += " = ";
            else if (c == '+' && (t.empty() || t.find_first_not_of(" \t") == std::string::npos)) t += ' ';
            else t += c;
        }
        std::istringstream s(t);
        std::vector<std::string> w;
        for (std::string x; s >> x;) w.push_back(x);
        for (size_t i = 1; i + 1 < w.size(); i++)
            if (w[i] == "=") model[cur][w[i - 1]] = w[i + 1];
    }
    std::vector<std::string> used = words(USED), all = used;
    for (auto& a : words(ASSUMED)) all.push_back(a);
    std::map<std::string, std::pair<double, double>> value;
    uint64_t h = 0xcbf29ce484222325ULL;
    for (const auto& name : all) {
        double v[2];
        for (int k : {0, 1}) {
            auto it = model[k].find(name);
            if (it == model[k].end()) {
                fprintf(stderr, "REFUSED: parameter %s missing\n", name.c_str());
                return 1;
            }
            char* end = nullptr;
            v[k] = std::strtod(it->second.c_str(), &end);
            if (*end || end == it->second.c_str() || !std::isfinite(v[k])) {
                fprintf(stderr, "REFUSED: parameter %s is not a number\n", name.c_str());
                return 1;
            }
        }
        value[name] = {v[0], v[1]};
        fnv(h, name.c_str(), name.size() + 1);
        for (double x : v) {
            uint64_t u;
            std::memcpy(&u, &x, 8);
            unsigned char le[8];
            for (int i = 0; i < 8; i++) le[i] = (unsigned char)(u >> (8 * i));
            fnv(h, le, 8);
        }
    }
    if (h != EXPECTED) {
        fprintf(stderr, "REFUSED: card values differ from those the table was proved for (digest %016llx)\n",
                (unsigned long long)h);
        return 1;
    }
    FILE* out = std::fopen(argv[2], "w");
    if (!out) {
        fprintf(stderr, "cannot write %s\n", argv[2]);
        return 2;
    }
    std::fprintf(out, "// Generated from the reader's model card. Do not commit or redistribute.\n");
    for (const auto& name : used)
        std::fprintf(out, "B %s=dec(nmos?%.17g:%.17g);\n", name.c_str(), value[name].first, value[name].second);
    std::fclose(out);
    printf("card values accepted (digest %016llx)\n", (unsigned long long)h);
    return 0;
}
