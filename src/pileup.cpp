#include <Rcpp.h>
#include <cctype>
using namespace Rcpp;

// Count A, C, G, T in samtools mpileup base strings.
// '.' and ',' are the reference base; '^' plus the following mapping-quality
// character marks a read start; '$' a read end; '+n'/'-n' introduce indel
// sequences of length n that are skipped; '*' and '#' are deletions.
// [[Rcpp::export(name = ".pileup_counts")]]
IntegerMatrix pileup_counts(const CharacterVector& bases,
                            const CharacterVector& ref) {
  const int n = bases.size();
  IntegerMatrix out(n, 4);
  for (int i = 0; i < n; ++i) {
    const std::string s = Rcpp::as<std::string>(bases[i]);
    const char r = std::toupper(Rcpp::as<std::string>(ref[i])[0]);
    size_t k = 0;
    while (k < s.size()) {
      char c = s[k];
      if (c == '^') { k += 2; continue; }
      if (c == '$') { ++k; continue; }
      if (c == '+' || c == '-') {
        ++k;
        int len = 0;
        while (k < s.size() && std::isdigit(static_cast<unsigned char>(s[k]))) {
          len = len * 10 + (s[k] - '0');
          ++k;
        }
        k += len;
        continue;
      }
      if (c == '.' || c == ',') c = r;
      switch (std::toupper(c)) {
        case 'A': out(i, 0)++; break;
        case 'C': out(i, 1)++; break;
        case 'G': out(i, 2)++; break;
        case 'T': out(i, 3)++; break;
        default: break;
      }
      ++k;
    }
  }
  colnames(out) = CharacterVector::create("A", "C", "G", "T");
  return out;
}
