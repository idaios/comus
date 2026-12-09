/*
  CoMuStats: summary statistics for FASTA alignments or ms-like output.

  Version 3.2 (2026). Changes from 3.1:
  - Header and rows are built from the same (name, value) list, so the columns
    can no longer be misaligned (in 3.1, -div, -npop and -maxdis shifted them).
  - ms input: loci with 0 segregating sites are reported instead of silently
    stopping the run; -outgroup works; -sfs has one column per sample size
    (it wrote past the end of its array); scrm/msms extra lines are skipped;
    -input - reads standard input (a pipe); haplotypes may contain N.
  - FASTA input: -div no longer crashes on N (Kimura's distance is computed
    here, on sites where both sequences have A, C, G or T); the per-population
    divergence was always printed as 0; AverageDivergence accumulated across
    alignments; -sfs ignored missing data incorrectly (N counted as an allele)
    and silently used sequence 1 as outgroup when none was given;
    -noheader -sfs crashed; -maxdis counted N as a difference and included
    the outgroup in the per-population values.
  - -slidwin used fixed window sizes and an empty range (always 0 windows),
    and treated the outgroup as an ordinary sample.
  - Pairwise Fst with an outgroup that is not the last sequence used the wrong
    sequences.
  - Exit status is 0 on success and 1 on error (it was 1 on success). User
    errors are reported with a message instead of an assertion.
  - Faster: one polymorphism table per data set (ms input built two), every
    statistic computed once, no memory leaks, buffered output.

  Statistics are computed with K. Thornton's libsequence (1.8.x). The unfolded
  SFS code started from ufs.cc in the libsequence examples.
*/

#include <Sequence/FST.hpp>
#include <Sequence/Fasta.hpp>
#include <Sequence/Alignment.hpp>
#include <Sequence/PolySites.hpp>
#include <Sequence/PolySNP.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <sys/time.h>
#include <vector>

using std::string;
using std::vector;
using Sequence::Fasta;
using Sequence::PolySites;
using Sequence::PolySNP;
using Sequence::FST;

static const double NaN = std::numeric_limits<double>::quiet_NaN();

/* ------------------------------------------------------------------------ */
/* Small utilities                                                           */
/* ------------------------------------------------------------------------ */

[[noreturn]] static void die(const string &msg)
{
  std::cerr << "CoMuStats: ERROR: " << msg << std::endl;
  exit(1);
}

static double gettime()
{
  struct timeval t;
  gettimeofday(&t, NULL);
  return t.tv_sec + t.tv_usec * 1e-6;
}

static string trim(const string &s)
{
  size_t b = s.find_first_not_of(" \t\r\n");
  if (b == string::npos) return "";
  size_t e = s.find_last_not_of(" \t\r\n");
  return s.substr(b, e - b + 1);
}

static vector<string> splitWords(const string &s)
{
  std::istringstream ss(s);
  vector<string> w;
  string x;
  while (ss >> x) w.push_back(x);
  return w;
}

static bool isBase(char c)
{
  c = toupper(c);
  return c == 'A' || c == 'C' || c == 'G' || c == 'T';
}

/* numbers are printed as by "cout << x" in version 3.1 (6 significant
   digits); NaN is always "nan" (never "-nan") */
static string fmt(double x)
{
  if (std::isnan(x)) return "nan";
  std::ostringstream o;
  o << x;
  return o.str();
}
static string fmt(unsigned x) { return std::to_string(x); }

/* One output line: a list of column names and their values. The header is
   printed from the names of the first line, and every later line must have
   exactly the same names. */
struct Row
{
  vector<string> names, values;
  void add(const string &name, const string &value)
  {
    names.push_back(name);
    values.push_back(value);
  }
  void add(const string &name, double v) { add(name, fmt(v)); }
  void add(const string &name, unsigned v) { add(name, fmt(v)); }
};

static string joinTabs(const vector<string> &v)
{
  string out;
  for (size_t i = 0; i < v.size(); ++i)
    {
      if (i) out += '\t';
      out += v[i];
    }
  out += '\n';
  return out;
}

/* ------------------------------------------------------------------------ */
/* Options                                                                   */
/* ------------------------------------------------------------------------ */

struct Options
{
  string input;
  bool ms = false, header = true, haveOutgroup = false, lastIsOutgroup = false;
  int outgroup = -1;              /* 0-based index in the input */
  vector<unsigned> config;        /* sample size of each population */
  bool divergence = false, sepPops = false, pairwiseFst = false;
  bool maxDisRel = false, sfs = false;
  bool windows = false;
  double winLength = 0, winStep = 0;
};

static void printVersions()
{
  fprintf(stderr, "\nCoMuStats version 3.2, 2026 (3.1: March 2016)\n");
  fprintf(stderr, "\n------------------ COMMENTS --------------------\n");
  fprintf(stderr, "Please cite the manuscript of CoMuS, as well as K. Thornton's libsequence.\n");
  fprintf(stderr, "The SFS code is based on ufs.cc of K. Thornton (see the examples of libsequence).\n");
  fprintf(stderr, "\n===================================\n\n");
}

static void usage()
{
  printVersions();
  fprintf(stderr,
"CoMuStats -input <file> [options]\n\n"
"Prints summary statistics, one line per data set (tab-separated).\n\n"
"-input <file>     FASTA file with one or more alignments, each one ending with\n"
"                  a line //. With -ms: ms (or scrm/msms) output. \"-\" = standard\n"
"                  input, e.g.  ms 20 100 -t 5 | CoMuStats -input - -ms\n"
"                  ms haplotypes may contain N (missing data).\n"
"-ms               the input is in ms format (default: FASTA)\n"
"-outgroup <i>     sequence i (1 = first) is the outgroup; \"last\" = the last one.\n"
"                  Adds ThetaH, ThetaL, FuLiD and FuLiF. With -ms, alleles are\n"
"                  then polarised by the outgroup, as with FASTA data.\n"
"-npop <k> <n1> ... <nk>\n"
"                  k populations with n1, ..., nk sequences, in input order, NOT\n"
"                  counting the outgroup. Adds Fst (Hudson, Boos & Kaplan 1992).\n"
"-sepPops          also the statistics of each population (needs -npop)\n"
"-pairwiseFst      Fst for every pair of populations (needs -npop)\n"
"-div              Kimura (1980) divergence from the outgroup: of one random\n"
"                  sequence, and the average over all sequences. FASTA only.\n"
"-maxdis           maximum pairwise difference divided by ThetaPi (maxDisRel)\n"
"-sfs              unfolded site frequency spectrum, sfs_0 ... sfs_n (n = sample\n"
"                  size without the outgroup). FASTA: needs -outgroup; sites with\n"
"                  missing data are skipped and sfs_0 includes invariant sites.\n"
"                  ms without -outgroup: 0 is the ancestral allele.\n"
"-slidwin <length> <step>\n"
"                  also statistics in sliding windows. FASTA: in bp; ms: in the\n"
"                  units of the positions (0-1), e.g. -slidwin 0.1 0.05\n"
"-noheader        do not print the header line\n"
"-v               print the version\n\n");
}

static unsigned parseUnsigned(const string &s, const string &opt)
{
  char *end;
  long v = strtol(s.c_str(), &end, 10);
  if (*end != '\0' || v < 0) die("option " + opt + ": \"" + s + "\" is not a non-negative integer");
  return (unsigned)v;
}

static double parseDouble(const string &s, const string &opt)
{
  char *end;
  double v = strtod(s.c_str(), &end);
  if (*end != '\0' || !(v > 0)) die("option " + opt + ": \"" + s + "\" is not a positive number");
  return v;
}

static Options parseOptions(int argc, char **argv)
{
  Options o;
  if (argc < 2)
    {
      usage();
      exit(1);
    }
  auto need = [&](int i, int k, const string &opt) {
    if (i + k >= argc) die("option " + opt + " needs " + std::to_string(k) + " value(s)");
  };
  for (int i = 1; i < argc; ++i)
    {
      string a = argv[i];
      if (a == "-sfs") o.sfs = true;
      else if (a == "-ms") o.ms = true;
      else if (a == "-slidwin")
        {
          need(i, 2, a);
          o.windows = true;
          o.winLength = parseDouble(argv[++i], a);
          o.winStep = parseDouble(argv[++i], a);
        }
      else if (a == "-v" || a == "--version")
        {
          printVersions();
          exit(0);
        }
      else if (a == "-h" || a == "--help")
        {
          usage();
          exit(0);
        }
      else if (a == "-input")
        {
          need(i, 1, a);
          o.input = argv[++i];
        }
      else if (a == "-noheader") o.header = false;
      else if (a == "-maxdis" || a == "-maxDisRel") o.maxDisRel = true;
      else if (a == "-npop")
        {
          need(i, 1, a);
          unsigned k = parseUnsigned(argv[++i], a);
          if (k == 0) die("-npop: the number of populations must be at least 1");
          need(i, k, a);
          o.config.clear();
          for (unsigned j = 0; j < k; ++j)
            {
              unsigned n = parseUnsigned(argv[++i], a);
              if (n == 0) die("-npop: every population needs at least one sequence");
              o.config.push_back(n);
            }
        }
      else if (a == "-outgroup")
        {
          need(i, 1, a);
          o.haveOutgroup = true;
          string v = argv[++i];
          if (v == "last") o.lastIsOutgroup = true;
          else
            {
              unsigned k = parseUnsigned(v, a);
              if (k == 0) die("-outgroup: sequences are numbered from 1");
              o.outgroup = (int)k - 1;
            }
        }
      else if (a == "-div") o.divergence = true;
      else if (a == "-sepPops") o.sepPops = true;
      else if (a == "-pairwiseFst") o.pairwiseFst = true;
      else die("argument " + a + " is not supported (run without arguments for help)");
    }
  if (o.input.empty()) die("no input file (-input <file>)");
  if (o.divergence && !o.haveOutgroup) die("-div needs -outgroup");
  if (o.divergence && o.ms) die("-div needs DNA sequences: it does not work with -ms");
  if ((o.sepPops || o.pairwiseFst) && o.config.empty()) die("-sepPops and -pairwiseFst need -npop");
  if (o.sfs && !o.ms && !o.haveOutgroup) die("-sfs with FASTA input needs -outgroup (to know the ancestral allele)");
  return o;
}

/* ------------------------------------------------------------------------ */
/* Input                                                                     */
/* ------------------------------------------------------------------------ */

/* Reads lines; one line can be put back. Unlike seekg(), this also works when
   the input is a pipe (-input -). */
struct LineReader
{
  std::istream &in;
  string pending;
  bool havePending = false;
  explicit LineReader(std::istream &s) : in(s) {}
  bool get(string &line)
  {
    if (havePending)
      {
        line.swap(pending);
        havePending = false;
        return true;
      }
    return (bool)std::getline(in, line);
  }
  void unget(const string &line)
  {
    pending = line;
    havePending = true;
  }
};

/* Reads the next FASTA alignment (up to a line starting with // or to the end
   of the file). Returns false when there are no more alignments. */
static bool readFasta(LineReader &in, vector<Fasta> &aln, long &lineNo)
{
  aln.clear();
  string line, name, seq;
  bool inSeq = false;
  while (in.get(line))
    {
      ++lineNo;
      string t = trim(line);
      if (t.empty()) continue;
      if (t[0] == '/')
        {
          if (t.size() > 1 && t[1] == '/' && (inSeq || !aln.empty())) break;
          continue;                         /* a lonely / or a leading // */
        }
      if (t[0] == '>')
        {
          if (inSeq) aln.push_back(Fasta(name, seq));
          name = t.substr(1);
          seq.clear();
          inSeq = true;
          continue;
        }
      if (!inSeq) die("line " + std::to_string(lineNo) + ": sequence data before the first '>' line");
      for (char c : t)
        if (!isspace((unsigned char)c)) seq += c;
    }
  if (inSeq) aln.push_back(Fasta(name, seq));
  if (aln.empty()) return false;
  for (size_t i = 1; i < aln.size(); ++i)
    if (aln[i].length() != aln[0].length())
      die("alignment ending at line " + std::to_string(lineNo) + ": sequence " + std::to_string(i + 1) +
          " has length " + std::to_string(aln[i].length()) + ", but sequence 1 has " +
          std::to_string(aln[0].length()));
  return true;
}

/* Reads the next ms data set. Lines other than "segsites", "positions" and
   the 0/1 haplotypes (trees, "time:", "prob:", ...) are ignored. A data set
   with 0 segregating sites gives nsam empty haplotypes. nsam is taken from the
   command line on the first line of the file, or from the first data set with
   segregating sites, or from -npop. Returns false at the end of the file. */
static bool readMs(LineReader &in, vector<double> &pos, vector<string> &hap, unsigned &nsam,
                   long &lineNo, bool &firstLine)
{
  pos.clear();
  hap.clear();
  string line;
  bool started = false;
  long segsites = -1;
  while (in.get(line))
    {
      ++lineNo;
      string t = trim(line);
      if (firstLine)
        {
          firstLine = false;
          vector<string> w = splitWords(t);
          if (w.size() > 1 && t.compare(0, 2, "//") != 0)
            {
              char *end;
              long n = strtol(w[1].c_str(), &end, 10);
              if (*end == '\0' && n > 0) nsam = (unsigned)n;
            }
        }
      if (!started)
        {
          if (t.compare(0, 2, "//") == 0) started = true;
          continue;
        }
      if (t.compare(0, 9, "segsites:") == 0)
        {
          segsites = atol(t.c_str() + 9);
          if (segsites == 0) break;
          continue;
        }
      if (t.compare(0, 10, "positions:") == 0)
        {
          std::istringstream ss(t.substr(10));
          double x;
          while (ss >> x) pos.push_back(x);
          if ((long)pos.size() != segsites)
            die("line " + std::to_string(lineNo) + ": " + std::to_string(pos.size()) +
                " positions, but segsites is " + std::to_string(segsites));
          /* now the haplotypes: exactly nsam lines if nsam is known */
          while (nsam == 0 || hap.size() < nsam)
            {
              if (!in.get(line)) break;
              t = trim(line);
              if (t.empty() || (t[0] != '0' && t[0] != '1' && t[0] != 'N'))
                {
                  in.unget(line);               /* not a haplotype: put it back */
                  break;
                }
              ++lineNo;
              if ((long)t.size() != segsites)
                die("line " + std::to_string(lineNo) + ": haplotype of length " + std::to_string(t.size()) +
                    ", but segsites is " + std::to_string(segsites));
              hap.push_back(t);
            }
          if (nsam == 0) nsam = hap.size();
          if (hap.size() != nsam)
            die("line " + std::to_string(lineNo) + ": found " + std::to_string(hap.size()) +
                " haplotypes, expected " + std::to_string(nsam));
          return true;
        }
    }
  if (segsites == 0)
    {
      if (nsam == 0)
        die("a data set has 0 segregating sites and the sample size is unknown: keep the ms "
            "command line as the first line of the file, or give -npop");
      hap.assign(nsam, "");
      return true;
    }
  if (started && segsites < 0) die("incomplete data set at the end of the file");
  return false;
}

/* ------------------------------------------------------------------------ */
/* Statistics                                                                */
/* ------------------------------------------------------------------------ */

/* Hudson's (1987) moment estimator of rho = 4Nc (Genetical Research 50:
   245-250). The arithmetic is that of Recombination::HudsonsC in libsequence
   1.8.9 (code by R. Hudson), so the values are the same, except that:
   - each pair of sequences is compared once, not twice, without calling
     toupper() for every character: this was 75% of the running time;
   - when the outgroup is not the last sequence, libsequence skipped the last
     ingroup sequence when it compared pairs; here all are used. */
namespace hudson
{
  const double CMAX = 10000;

  double g(int totsam, double c)
  {
    double n = double(totsam), r97 = sqrt(97.), x = 13. + r97, y = 13. - r97;
    double i2 = (log(((2. * c + y) * x) / ((2. * c + x) * y))) / r97;
    double i1 = (0.5) * log((c * c + 13. * c + 18.) / 18.) - 13. * i2 / 2.;
    double sumpd = (-c + (c - 1.) * i1 + 2. * (7. * c + 9.) * i2) / (c * c);
    double b1 = 1. / 2. + 1. / c + ((5. - c) * i1 - 18. * (c + 1.) * i2) / (c * c);
    double b2 = -1. / 2. + 2. / c - 2. * ((c + 9.) * i1 + 2. * (2. * c + 9.) * i2) / (c * c);
    double b3 = -2. / c + 2. * ((c + 7.) * i1 + 6. * (c + 3.) * i2) / (c * c);
    double esk = sumpd + b1 / n + b2 / (n * n) + b3 / (n * n * n);
    return (2. * esk);
  }

  double solveit(int totsam, double stat)
  {
    const double deps = std::numeric_limits<double>::epsilon(), feps = std::numeric_limits<float>::epsilon();
    double xbig = 10., xsmall = feps;
    if (fabs(g(totsam, xsmall)) - stat <= deps) return (xsmall);
    while (fabs(g(totsam, xbig)) - stat >= deps && xbig < CMAX) xbig += 10.;
    if ((xbig >= CMAX) && fabs(g(totsam, xbig) - stat) > deps) return (CMAX);
    if (xbig > 10.) xsmall = xbig - 10.;
    while ((xbig - xsmall) > feps)
      {
        double xtemp = (xbig + xsmall) / 2.;
        if (fabs(g(totsam, xtemp)) - stat > deps) xsmall = xtemp;
        else xbig = xtemp;
      }
    return ((xbig + xsmall) / 2.);
  }
}

static double hudsonsC(const PolySites &t, int og, unsigned numPoly)
{
  if (numPoly == 0) return NaN;
  vector<string> rows;                       /* upper-case ingroup rows */
  for (unsigned i = 0; i < t.size(); ++i)
    if ((int)i != og)
      {
        string r = t[i];
        for (char &c : r) c = (char)toupper(c);
        rows.push_back(r);
      }
  int totsam = rows.size();
  unsigned ss = t.numsites();

  /* sum of h and h^2 over the sites (h = heterozygosity of the site) */
  double sumhi = 0., sumhisq = 0.;
  for (unsigned i = 0; i < ss; ++i)
    {
      unsigned a = 0, gg = 0, c = 0, tt = 0, zero = 0, one = 0;
      int samplesize = totsam;
      for (const string &r : rows)
        switch (r[i])
          {
          case 'A': ++a; break;
          case 'G': ++gg; break;
          case 'C': ++c; break;
          case 'T': ++tt; break;
          case '0': ++zero; break;
          case '1': ++one; break;
          case 'N': --samplesize; break;
          default: break;
          }
      double SSH = 0., denom = (double(samplesize) * (double(samplesize) - 1.0));
      SSH += (a > 0) ? double(a) * double(a - 1) / denom : 0.;
      SSH += (gg > 0) ? double(gg) * double(gg - 1) / denom : 0.;
      SSH += (c > 0) ? double(c) * double(c - 1) / denom : 0.;
      SSH += (tt > 0) ? double(tt) * double(tt - 1) / denom : 0.;
      SSH += (zero > 0) ? double(zero) * double(zero - 1) / denom : 0.;
      SSH += (one > 0) ? double(one) * double(one - 1) / denom : 0.;
      sumhi += (1.0 - SSH);
      sumhisq += pow(1.0 - SSH, 2.0);
    }

  /* variance of the number of differences over all ordered pairs, the
     diagonal (0 differences) included, summed in libsequence's order */
  bool missing = false;
  for (const string &r : rows)
    if (r.find('N') != string::npos) missing = true;
  vector<int> d(totsam * totsam, 0);
  for (int i = 0; i < totsam; ++i)
    for (int j = i + 1; j < totsam; ++j)
      {
        const char *x = rows[i].data(), *y = rows[j].data();
        int nd = 0;
        unsigned k = 0;
        if (!missing)
          /* 8 characters at a time: count the bytes that differ */
          for (; k + 8 <= ss; k += 8)
            {
              uint64_t a, b;
              memcpy(&a, x + k, 8);
              memcpy(&b, y + k, 8);
              uint64_t v = a ^ b, m = 0x7f7f7f7f7f7f7f7fULL;
              v = ~(((v & m) + m) | v | m);    /* high bit set where the byte is 0 */
              nd += 8 - __builtin_popcountll(v);
            }
        for (; k < ss; ++k)
          nd += (x[k] != y[k] && x[k] != 'N' && y[k] != 'N');
        d[i * totsam + j] = d[j * totsam + i] = nd;
      }
  double nsam = double(totsam), meandiffs = 0., Svar = 0.;
  for (int v : d) meandiffs += double(v);
  meandiffs /= pow(nsam, 2.0);
  for (int v : d) Svar += pow((double(v) - meandiffs), 2);
  Svar /= pow(nsam, 2.);

  double stat = (Svar - sumhi + sumhisq) / (sumhi * sumhi);
  return hudson::solveit(totsam, stat);
}

/* Depaulis & Veuille's K and H and Wall's B, B' and Q, as computed by
   libsequence 1.8.9 (PolySNP::DepaulisVeuilleStatistics and WallStats), but
   with plain string comparisons instead of Sequence::Different(), which calls
   toupper() for every character. Valid only if the ingroup contains nothing
   but A, C, G, T or 0, 1 (no missing data, no gaps); otherwise "clean" is
   false and libsequence's own functions are used. */
struct HapStats
{
  bool clean = false;
  unsigned K = 0, Bprime = 0;
  double H = 0, B = 0, Q = 0;
};

static HapStats hapStats(const PolySites &t, int og, unsigned numPoly)
{
  HapStats h;
  vector<const string *> rows;
  for (unsigned i = 0; i < t.size(); ++i)
    if ((int)i != og)
      {
        for (char c : t[i])
          if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != '0' && c != '1') return h;
        rows.push_back(&t[i]);
      }
  h.clean = true;
  unsigned n = rows.size(), nsites = t.numsites();

  /* haplotypes, in lexicographic order (the order of libsequence's set) */
  if (numPoly == 0)
    {
      h.K = 1;
      h.H = 0.;
    }
  else
    {
      std::map<string, unsigned> hap;
      for (auto r : rows) ++hap[*r];
      h.K = hap.size();
      h.H = 1.0;
      for (auto &x : hap) h.H -= pow(double(x.second) / n, 2.0);
      h.H *= n / (n - 1.0);
    }

  /* Wall's statistics: number of states at each site */
  vector<unsigned> ns(nsites);
  unsigned S = 0;
  for (unsigned k = 0; k < nsites; ++k)
    {
      bool seen[256] = {false};
      unsigned c = 0;
      for (auto r : rows)
        if (!seen[(unsigned char)(*r)[k]]) seen[(unsigned char)(*r)[k]] = true, ++c;
      ns[k] = c;
      if (c == 2) ++S;
    }
  if (S > 1)
    {
      unsigned nhap_left = std::numeric_limits<unsigned>::max(), A = 0;
      for (unsigned site1 = 0; site1 < nsites - 1; ++site1)
        for (unsigned site2 = site1 + 1; site2 < nsites; ++site2)
          if (ns[site1] == 2 && ns[site2] == 2)
            {
              /* number of different two-site haplotypes */
              char a1 = (*rows[0])[site1], b1 = (*rows[0])[site2];
              bool cfg[4] = {false};
              for (auto r : rows) cfg[2 * ((*r)[site1] != a1) + ((*r)[site2] != b1)] = true;
              unsigned nhap_curr = cfg[0] + cfg[1] + cfg[2] + cfg[3];
              if (site1 == 0)
                {
                  if (nhap_curr == 2) ++h.Bprime, ++A;
                }
              else
                {
                  if (nhap_curr == 2) ++h.Bprime;
                  if (nhap_curr == 2 && nhap_left != 2) ++A;
                }
              nhap_left = nhap_curr;
              site1 = site2;
            }
      h.B = double(h.Bprime) / (double(S - 1));
      h.Q = (double(h.Bprime) + double(A)) / (double(S));
    }
  else
    {
      h.B = NaN;
      h.Bprime = 0;
      h.Q = NaN;
    }
  return h;
}

/* the 20 statistics that need no outgroup; suffix = "" or the population */
static void addBasic(Row &r, const PolySNP &a, const PolySites &t, int og, const string &sfx)
{
  r.add("ThetaPi" + sfx, a.ThetaPi());
  r.add("ThetaW" + sfx, a.ThetaW());
  r.add("VarPi" + sfx, a.VarPi());
  r.add("StochasticVarPi" + sfx, a.StochasticVarPi());
  r.add("SamplingVarPi" + sfx, a.SamplingVarPi());
  r.add("VarThetaW" + sfx, a.VarThetaW());
  r.add("NumPoly" + sfx, a.NumPoly());
  r.add("NumMutations" + sfx, a.NumMutations());
  r.add("NumSingletons" + sfx, a.NumSingletons());
  r.add("TajimaD" + sfx, a.TajimasD());
  r.add("Hprime" + sfx, a.Hprime());
  r.add("Dnominator" + sfx, a.Dnominator());
  r.add("FuLiDStar" + sfx, a.FuLiDStar());
  r.add("FuLiFStar" + sfx, a.FuLiFStar());
  HapStats h = hapStats(t, og, a.NumPoly());
  if (h.clean)
    {
      r.add("DandVH" + sfx, h.H);
      r.add("DandVK" + sfx, h.K);
      r.add("WallsB" + sfx, h.B);
      r.add("WallsBprime" + sfx, h.Bprime);
      r.add("WallsQ" + sfx, h.Q);
    }
  else
    {
      r.add("DandVH" + sfx, a.DandVH());
      r.add("DandVK" + sfx, a.DandVK());
      r.add("WallsB" + sfx, a.WallsB());
      r.add("WallsBprime" + sfx, a.WallsBprime());
      r.add("WallsQ" + sfx, a.WallsQ());
    }
  r.add("HudsonsC" + sfx, hudsonsC(t, og, a.NumPoly()));
}

static void addOutgroupStats(Row &r, const PolySNP &a, const string &sfx)
{
  r.add("ThetaH" + sfx, a.ThetaH());
  r.add("ThetaL" + sfx, a.ThetaL());
  r.add("FuLiD" + sfx, a.FuLiD());
  r.add("FuLiF" + sfx, a.FuLiF());
}

/* Kimura (1980) distance, over the sites where both sequences have A, C, G
   or T (any case). NaN if no such site or if the distance is not defined. */
static double kimura80(const string &a, const string &b)
{
  unsigned n = 0, ts = 0, tv = 0;
  for (size_t i = 0; i < a.size(); ++i)
    {
      char x = toupper(a[i]), y = toupper(b[i]);
      if (!isBase(x) || !isBase(y)) continue;
      ++n;
      if (x == y) continue;
      bool purX = (x == 'A' || x == 'G'), purY = (y == 'A' || y == 'G');
      if (purX == purY) ++ts;
      else ++tv;
    }
  if (n == 0) return NaN;
  double P = (double)ts / n, Q = (double)tv / n;
  double w1 = 1.0 - 2.0 * P - Q, w2 = 1.0 - 2.0 * Q;
  if (w1 <= 0 || w2 <= 0) return NaN;
  return -0.5 * log(w1) - 0.25 * log(w2) + 0.0;   /* + 0.0: never print -0 */
}

/* number of differences; for DNA only sites where both have A, C, G or T */
static unsigned differences(const string &a, const string &b, bool dna)
{
  unsigned d = 0;
  for (size_t i = 0; i < a.size(); ++i)
    if (a[i] != b[i])
      {
        if (!dna) ++d;
        else if (isBase(a[i]) && isBase(b[i]) && toupper(a[i]) != toupper(b[i])) ++d;
      }
  return d;
}

/* largest number of differences between two of the sequences in idx */
static unsigned maxDistance(const vector<string> &seqs, const vector<unsigned> &idx, bool dna)
{
  unsigned m = 0;
  for (size_t i = 0; i < idx.size(); ++i)
    for (size_t j = i + 1; j < idx.size(); ++j)
      m = std::max(m, differences(seqs[idx[i]], seqs[idx[j]], dna));
  return m;
}

/* Unfolded SFS of the sequences in idx. With an outgroup (og >= 0), the
   ancestral allele is the outgroup's; otherwise (ms data) it is '0'. Sites
   with missing data or a missing outgroup base are skipped; at a site with
   three or more alleles every derived allele is counted. "extraZero" is added
   to sfs_0 (the invariant sites of a FASTA alignment). */
static vector<unsigned> unfoldedSFS(const PolySites &t, const vector<unsigned> &idx, int og, bool dna,
                                    unsigned extraZero, unsigned &skipped)
{
  vector<unsigned> u(idx.size() + 1, 0);
  u[0] = extraZero;
  for (auto s = t.sbegin(); s != t.send(); ++s)
    {
      const string &col = s->second;
      char anc = og >= 0 ? (char)toupper(col[og]) : '0';
      if (dna && !isBase(anc))
        {
          ++skipped;
          continue;
        }
      std::map<char, unsigned> counts;
      bool ok = true;
      for (unsigned i : idx)
        {
          char c = toupper(col[i]);
          if (dna ? !isBase(c) : (c != '0' && c != '1'))
            {
              ok = false;
              break;
            }
          ++counts[c];
        }
      if (!ok)
        {
          ++skipped;
          continue;
        }
      unsigned derived = 0;
      for (auto &c : counts)
        if (c.first != anc)
          {
            ++u[c.second];
            ++derived;
          }
      if (derived == 0) ++u[0];
    }
  return u;
}

/* the columns of one data set (the table holds ALL input sequences) */
struct Dataset
{
  bool dna;                      /* FASTA (true) or ms (false) */
  unsigned length;               /* FASTA: alignment length */
  vector<string> seqs;           /* all sequences, outgroup included */
  vector<double> pos;            /* ms positions */
  int og;                        /* index of the outgroup, -1 if none */
  vector<unsigned> ingroup;      /* indices of the other sequences */
  vector<vector<unsigned>> pops; /* indices of each population */
};

/* builds the polymorphism table of the sequences in idx (+ the outgroup if
   withOg); returns the index of the outgroup in the table, or -1 */
static std::unique_ptr<PolySites> makeTable(const Dataset &d, const vector<unsigned> &idx, bool withOg,
                                            int &ogInTable)
{
  vector<unsigned> all = idx;
  ogInTable = -1;
  if (withOg && d.og >= 0)
    {
      ogInTable = all.size();
      all.push_back(d.og);
    }
  if (d.dna)
    {
      vector<Fasta> v;
      v.reserve(all.size());
      for (unsigned i : all) v.push_back(Fasta(std::to_string(i), d.seqs[i]));
      if (Sequence::Alignment::Gapped(v)) Sequence::Alignment::RemoveTerminalGaps(v);
      return std::unique_ptr<PolySites>(new PolySites(v));
    }
  vector<string> h;
  h.reserve(all.size());
  for (unsigned i : all) h.push_back(d.seqs[i]);
  return std::unique_ptr<PolySites>(new PolySites(d.pos, h));
}

static std::unique_ptr<PolySNP> analyse(const PolySites *t, int ogInTable)
{
  if (ogInTable >= 0) return std::unique_ptr<PolySNP>(new PolySNP(t, true, (unsigned)ogInTable));
  return std::unique_ptr<PolySNP>(new PolySNP(t));
}

/* ------------------------------------------------------------------------ */
/* main                                                                      */
/* ------------------------------------------------------------------------ */

int main(int argc, char **argv)
{
  std::ios::sync_with_stdio(false);
  Options o = parseOptions(argc, argv);
  std::ifstream file;
  if (o.input != "-")
    {
      file.open(o.input);
      if (!file.is_open()) die("cannot open file " + o.input);
    }
  LineReader in(o.input == "-" ? std::cin : file);

  double t0 = gettime();
  vector<string> headerNames;
  unsigned nsam = 0;
  if (o.ms && !o.config.empty())
    {
      for (unsigned n : o.config) nsam += n;
      if (o.haveOutgroup) ++nsam;
    }
  long lineNo = 0, cnt = 0;
  unsigned long skippedSites = 0;
  bool firstLine = true;
  vector<Fasta> aln;
  Dataset d;
  string out;                                  /* output buffer */

  while (true)
    {
      /* ---- read the next data set ---- */
      d.seqs.clear();
      d.pos.clear();
      if (o.ms)
        {
          d.dna = false;
          if (!readMs(in, d.pos, d.seqs, nsam, lineNo, firstLine)) break;
          d.length = 0;
        }
      else
        {
          d.dna = true;
          if (!readFasta(in, aln, lineNo)) break;
          for (auto &f : aln) d.seqs.push_back(f.GetSeq());
          d.length = d.seqs[0].size();
        }
      ++cnt;
      unsigned N = d.seqs.size();
      d.og = -1;
      if (o.haveOutgroup)
        {
          d.og = o.lastIsOutgroup ? (int)N - 1 : o.outgroup;
          if (d.og >= (int)N)
            die("data set " + std::to_string(cnt) + " has " + std::to_string(N) +
                " sequences: there is no sequence " + std::to_string(d.og + 1) + " for the outgroup");
        }
      d.ingroup.clear();
      for (unsigned i = 0; i < N; ++i)
        if ((int)i != d.og) d.ingroup.push_back(i);
      unsigned n = d.ingroup.size();
      if (n < 2) die("data set " + std::to_string(cnt) + " has fewer than 2 sequences (outgroup excluded)");
      d.pops.clear();
      if (!o.config.empty())
        {
          unsigned sum = 0, k = 0;
          for (unsigned c : o.config) sum += c;
          if (sum != n)
            die("-npop: the population sizes add up to " + std::to_string(sum) + ", but data set " +
                std::to_string(cnt) + " has " + std::to_string(n) + " sequences (outgroup excluded)");
          for (unsigned c : o.config)
            {
              d.pops.push_back(vector<unsigned>(d.ingroup.begin() + k, d.ingroup.begin() + k + c));
              k += c;
            }
        }

      Row row;

      /* ---- statistics of each population ---- */
      if (o.sepPops)
        for (size_t p = 0; p < d.pops.size(); ++p)
          {
            string sfx = std::to_string(p);
            int ogT;
            auto t = makeTable(d, d.pops[p], true, ogT);
            auto a = analyse(t.get(), ogT);
            double pi = a->ThetaPi();
            addBasic(row, *a, *t, ogT, sfx);
            if (o.divergence)
              {
                const vector<unsigned> &pp = d.pops[p];
                double av = 0;
                unsigned ok = 0;
                for (unsigned i : pp)
                  {
                    double k = kimura80(d.seqs[i], d.seqs[d.og]);
                    if (!std::isnan(k)) av += k, ++ok;
                  }
                row.add("Divergence" + sfx, kimura80(d.seqs[pp[rand() % pp.size()]], d.seqs[d.og]));
                row.add("AverageDivergence" + sfx, ok ? av / ok : NaN);
              }
            if (o.haveOutgroup) addOutgroupStats(row, *a, sfx);
            if (o.maxDisRel) row.add("maxDisRel" + sfx, maxDistance(d.seqs, d.pops[p], d.dna) / pi);
            if (o.sfs)
              {
                /* the population table has the outgroup last (index pops[p].size()) */
                vector<unsigned> idx(d.pops[p].size());
                for (unsigned i = 0; i < idx.size(); ++i) idx[i] = i;
                unsigned extra = d.dna ? d.length - t->numsites() : 0, skip = 0;
                vector<unsigned> u = unfoldedSFS(*t, idx, ogT, d.dna, extra, skip);
                for (size_t j = 0; j < u.size(); ++j)
                  row.add("sfs_" + sfx + "_" + std::to_string(j), u[j]);
              }
          }

      /* ---- Fst of every pair of populations ---- */
      if (o.pairwiseFst)
        for (size_t p1 = 0; p1 + 1 < d.pops.size(); ++p1)
          for (size_t p2 = p1 + 1; p2 < d.pops.size(); ++p2)
            {
              vector<unsigned> idx = d.pops[p1];
              idx.insert(idx.end(), d.pops[p2].begin(), d.pops[p2].end());
              int ogT;
              auto t = makeTable(d, idx, false, ogT);
              unsigned conf[2] = {(unsigned)d.pops[p1].size(), (unsigned)d.pops[p2].size()};
              FST f(t.get(), 2, conf, NULL, false, 0);
              row.add("Fst_" + std::to_string(p1) + "_" + std::to_string(p2), f.HBK());
            }

      if (o.windows) row.add("window", 0u);

      /* ---- all the sequences together ---- */
      vector<unsigned> all(N);
      for (unsigned i = 0; i < N; ++i) all[i] = i;
      int ogT = d.og;
      auto table = makeTable(d, all, false, ogT);
      ogT = d.og;
      auto a = analyse(table.get(), ogT);
      double pi = a->ThetaPi();
      addBasic(row, *a, *table, ogT, "");
      if (o.divergence)
        {
          double av = 0;
          unsigned ok = 0;
          for (unsigned i : d.ingroup)
            {
              double k = kimura80(d.seqs[i], d.seqs[d.og]);
              if (!std::isnan(k)) av += k, ++ok;
            }
          row.add("Divergence", kimura80(d.seqs[d.ingroup[rand() % n]], d.seqs[d.og]));
          row.add("AverageDivergence", ok ? av / ok : NaN);
        }
      if (o.haveOutgroup) addOutgroupStats(row, *a, "");
      if (!o.config.empty())
        {
          /* Fst does not use the outgroup: compute it on the ingroup only
             (libsequence's FST gives wrong values when the outgroup is not
             the last sequence) */
          int none;
          auto ig = d.og >= 0 ? makeTable(d, d.ingroup, false, none) : nullptr;
          FST f(ig ? ig.get() : table.get(), o.config.size(), o.config.data(), NULL, false, 0);
          row.add("Fst", f.HBK());
        }
      if (o.maxDisRel) row.add("maxDisRel", maxDistance(d.seqs, d.ingroup, d.dna) / pi);
      if (o.sfs)
        {
          unsigned extra = d.dna ? d.length - table->numsites() : 0, skip = 0;
          vector<unsigned> u = unfoldedSFS(*table, d.ingroup, d.og, d.dna, extra, skip);
          skippedSites += skip;
          for (size_t j = 0; j < u.size(); ++j) row.add("sfs_" + std::to_string(j), u[j]);
        }

      /* ---- header (once) and the line of this data set ---- */
      if (headerNames.empty())
        {
          headerNames = row.names;
          if (o.header) out += joinTabs(headerNames);
        }
      else if (row.names != headerNames)
        die("data set " + std::to_string(cnt) + " has a different number of sequences than the first "
            "one, so its columns differ (e.g. sfs_*); analyse such files separately");
      out += joinTabs(row.values);

      /* ---- sliding windows: same columns, NA where not computed ---- */
      if (o.windows)
        {
          /* Windows [start, start + length), moved by step, until a window reaches
             the end. FASTA: sites are numbered 1..L; ms: positions are in [0, 1).
             (libsequence's PolyTableSlice dropped the last partial window and
             counted a SNP on a boundary in two windows.) */
          double start = d.dna ? 1.0 : 0.0, stop = d.dna ? d.length + 1.0 : 1.0;
          auto first = table->sbegin(), last = table->send();
          for (unsigned i = 0;; ++i)
            {
              double wb = start + i * o.winStep, we = wb + o.winLength;
              if (wb >= stop) break;
              auto lo = std::lower_bound(first, last, wb, [](const Sequence::polymorphicSite &p, double v) { return p.first < v; });
              auto hi = std::lower_bound(lo, last, we, [](const Sequence::polymorphicSite &p, double v) { return p.first < v; });
              PolySites ws(lo, hi);
              Row wr;
              auto wa = analyse(&ws, d.og);
              size_t k = 0;
              /* columns before the window index: NA */
              while (headerNames[k] != "window") wr.add(headerNames[k++], "NA");
              wr.add("window", i + 1);
              addBasic(wr, *wa, ws, d.og, "");
              if (o.divergence) wr.add("Divergence", "NA"), wr.add("AverageDivergence", "NA");
              if (o.haveOutgroup) addOutgroupStats(wr, *wa, "");
              k = wr.names.size();
              while (k < headerNames.size()) wr.add(headerNames[k++], "NA");
              out += joinTabs(wr.values);
              if (we >= stop) break;
            }
        }

      if (out.size() > (1u << 16))
        {
          fwrite(out.data(), 1, out.size(), stdout);
          out.clear();
        }
      if (cnt % 1000 == 0) fprintf(stderr, "%ld data sets, %.2f s\n", cnt, gettime() - t0);
    }

  fwrite(out.data(), 1, out.size(), stdout);
  fflush(stdout);
  if (cnt == 0) die("no data set found in " + o.input);
  if (skippedSites > 0)
    fprintf(stderr, "-sfs: %lu sites with missing data or an unknown outgroup base were skipped\n", skippedSites);
  fprintf(stderr, "%ld data sets, total time %.3f s\n", cnt, gettime() - t0);
  return 0;
}
