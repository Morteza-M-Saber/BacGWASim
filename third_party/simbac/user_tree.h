// User-provided clonal genealogy for SimBac (option -t).
//
// This file is part of a modified version of SimBac and is distributed under
// the same terms: GNU General Public License, version 3 or (at your option)
// any later version. See GNU_GPL.txt.
//
// The tree must be in the same format as SimBac's own clonal genealogy output
// (option -c): rooted, strictly binary Newick, branch lengths in SimBac's
// coalescent time units, ultrametric (all tips at time 0), tips labelled with
// the integers 0..N-1, each exactly once.

#ifndef USER_TREE_H
#define USER_TREE_H

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

// One clonal coalescence of the user tree: at time `age`, the clonal lineages
// carrying tree nodes `child1` and `child2` merge into tree node `node`.
// Tree nodes 0..n-1 are the tips; internal nodes are numbered from n upwards.
struct ClonalEvent {
  double age;
  int child1;
  int child2;
  int node;
  int order;  // post-order index, breaks ties between equal ages
};

class UserTree {
 public:
  int n;                       // number of tips
  vector<ClonalEvent> events;  // sorted by age (children always before parents)

  explicit UserTree(const string &path) {
    ifstream in(path.c_str());
    if (!in) throw runtime_error("cannot open tree file " + path);
    stringstream buf;
    buf << in.rdbuf();
    text = buf.str();
    pos = 0;
    nextInternal = 0;
    order = 0;
    skipSpace();
    double rootAge = parseNode(true).age;
    (void)rootAge;
    skipSpace();
    if (pos < text.size() && text[pos] == ';') ++pos;
    skipSpace();
    if (pos != text.size()) fail("unexpected text after the tree");
    finish();
  }

 private:
  struct Parsed {
    int id;      // tip label, or -(k+1) for the k-th internal node before renumbering
    double age;  // time above the tips
  };
  string text;
  size_t pos;
  int nextInternal;
  int order;
  vector<int> tips;
  vector<ClonalEvent> raw;  // children may still use provisional internal ids

  void fail(const string &msg) {
    ostringstream o;
    o << "invalid tree (-t): " << msg << " (near character " << pos << ")";
    throw runtime_error(o.str());
  }
  void skipSpace() {
    while (pos < text.size() && isspace((unsigned char)text[pos])) ++pos;
  }
  string readLabel() {
    skipSpace();
    size_t start = pos;
    while (pos < text.size() && text[pos] != ':' && text[pos] != ',' && text[pos] != ')' &&
           text[pos] != '(' && text[pos] != ';' && !isspace((unsigned char)text[pos]))
      ++pos;
    return text.substr(start, pos - start);
  }
  double readLength(bool optional) {
    skipSpace();
    if (pos < text.size() && text[pos] == ':') {
      ++pos;
      skipSpace();
      const char *begin = text.c_str() + pos;
      char *end = NULL;
      double v = strtod(begin, &end);
      if (end == begin) fail("missing branch length after ':'");
      pos += end - begin;
      if (v < 0) fail("negative branch length");
      return v;
    }
    if (!optional) fail("every branch needs a length (':<number>')");
    return 0.0;
  }
  // Parses a subtree; returns its id and age. Branch length above it is read by the caller.
  Parsed parseNode(bool isRoot) {
    skipSpace();
    if (pos >= text.size()) fail("unexpected end of tree");
    Parsed p;
    if (text[pos] == '(') {
      ++pos;
      vector<Parsed> kids;
      vector<double> lens;
      while (true) {
        Parsed c = parseNode(false);
        double len = readLength(false);
        kids.push_back(c);
        lens.push_back(len);
        skipSpace();
        if (pos < text.size() && text[pos] == ',') { ++pos; continue; }
        if (pos < text.size() && text[pos] == ')') { ++pos; break; }
        fail("expected ',' or ')'");
      }
      if (kids.size() != 2) fail("tree must be strictly binary (every internal node has 2 children)");
      readLabel();  // optional internal label, ignored
      double a1 = kids[0].age + lens[0], a2 = kids[1].age + lens[1];
      // SimBac writes 6 significant digits, so allow small rounding differences
      double tol = 1e-4 * max(a1, a2) + 1e-12;
      if (fabs(a1 - a2) > tol) fail("tree must be ultrametric (all tips at the same distance from the root)");
      p.age = 0.5 * (a1 + a2);
      p.id = -(++nextInternal);
      ClonalEvent e;
      e.age = p.age;
      e.child1 = kids[0].id;
      e.child2 = kids[1].id;
      e.node = p.id;
      e.order = order++;
      raw.push_back(e);
    } else {
      string label = readLabel();
      if (label.empty()) fail("tip without a label");
      char *end = NULL;
      long v = strtol(label.c_str(), &end, 10);
      if (*end != '\0' || v < 0) fail("tip labels must be integers 0..N-1, got '" + label + "'");
      p.id = (int)v;
      p.age = 0.0;
      tips.push_back(p.id);
    }
    if (isRoot) readLength(true);  // optional root branch, ignored
    return p;
  }
  void finish() {
    n = tips.size();
    if (n < 2) throw runtime_error("invalid tree (-t): need at least 2 tips");
    vector<int> seen(n, 0);
    for (size_t i = 0; i < tips.size(); ++i) {
      if (tips[i] >= n) throw runtime_error("invalid tree (-t): tip labels must be 0..N-1 (N = number of tips)");
      if (seen[tips[i]]++) throw runtime_error("invalid tree (-t): duplicate tip label");
    }
    // Provisional internal id -(k+1) -> final id n+k-1
    events = raw;
    for (size_t i = 0; i < events.size(); ++i) {
      if (events[i].child1 < 0) events[i].child1 = n - events[i].child1 - 1;
      if (events[i].child2 < 0) events[i].child2 = n - events[i].child2 - 1;
      events[i].node = n - events[i].node - 1;
    }
    stable_sort(events.begin(), events.end(), byAge);
  }
  static bool byAge(const ClonalEvent &a, const ClonalEvent &b) {
    if (a.age != b.age) return a.age < b.age;
    return a.order < b.order;
  }
};

#endif
