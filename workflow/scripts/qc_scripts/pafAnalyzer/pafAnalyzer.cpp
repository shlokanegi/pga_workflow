#include "CLI11.hpp"

#include <boost/algorithm/string.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace std;

const string version = "5";

// ---------------------------------------------------------------------------
// Q value: -10 * log10(rate). Returns inf for rate 0.
// ---------------------------------------------------------------------------
double Q(double rate) {
    if (rate <= 0.)
        return numeric_limits<double>::infinity();
    return -10. * log10(rate);
}

// Calculate median of a vector of doubles.
double median(vector<double>& values) {
    if (values.empty())
        return 0.0;
    sort(values.begin(), values.end());
    const size_t n = values.size();
    if (n % 2 == 0)
        return (values[n / 2 - 1] + values[n / 2]) / 2.0;
    return values[n / 2];
}

// ---------------------------------------------------------------------------
// Reference and contig (assembled) segments.
// ---------------------------------------------------------------------------
class Segment {
public:
    string name;
    int length;
    Segment() : length(0) {}
    Segment(const string& name, int length) : name(name), length(length) {}
};
map<string, Segment> referenceSegments;
map<string, Segment> assembledSegments;

class SegmentPortion {
public:
    string name;
    int begin;
    int end;
    int length() const { return end - begin; }
    int center() const { return (end + begin) / 2; }
};

// ---------------------------------------------------------------------------
// Alignment: one PAF line.
// ---------------------------------------------------------------------------
struct Alignment {
    SegmentPortion referenceSegmentPortion;
    SegmentPortion assembledSegmentPortion;
    string strand;
    int matchingBaseCount;
    int alignmentLength;
    int mappingQuality;
    bool isPrimary;  // true if tp:A:P (primary), false if tp:A:S (secondary) or missing
    vector<pair<int, char>> cigarData;
    string rawPafLine;  // for rejected output

    int assembledAlignedLength() const {
        return assembledSegmentPortion.end - assembledSegmentPortion.begin;
    }
    double identity() const {
        return alignmentLength > 0
            ? double(matchingBaseCount) / double(alignmentLength)
            : 0.;
    }
    bool overlapsOnQuery(const Alignment& other) const {
        return !(assembledSegmentPortion.end <= other.assembledSegmentPortion.begin ||
                 other.assembledSegmentPortion.end <= assembledSegmentPortion.begin);
    }
};

// Contig -> all alignments for that contig.
map<string, vector<Alignment>> alignmentsByContig;

// ---------------------------------------------------------------------------
// Best alignment ordering: matches (desc) -> MAPQ (desc) -> primary (P) -> aligned length (desc) -> identity (desc).
// ---------------------------------------------------------------------------
bool alignmentBetter(const Alignment& a, const Alignment& b) {
    // 1. Total number of matches (highest first)
    if (a.matchingBaseCount != b.matchingBaseCount)
        return a.matchingBaseCount > b.matchingBaseCount;
    // 2. MAPQ (highest first)
    if (a.mappingQuality != b.mappingQuality)
        return a.mappingQuality > b.mappingQuality;
    // 3. Primary alignment (P) preferred over secondary (S)
    if (a.isPrimary != b.isPrimary)
        return a.isPrimary;  // true (primary) > false (secondary)
    // 4. Aligned length (longest first)
    if (a.alignmentLength != b.alignmentLength)
        return a.alignmentLength > b.alignmentLength;
    // 5. Identity (highest first)
    const double ia = a.identity(), ib = b.identity();
    return ia > ib;
}

// ---------------------------------------------------------------------------
// Select best alignment(s) per contig: single best, or best + non-overlapping splits.
// Returns indices into sorted alignments for this contig.
// ---------------------------------------------------------------------------
vector<size_t> selectBestPerContig(const vector<Alignment>& alignments) {
    if (alignments.empty())
        return {};
    vector<size_t> order(alignments.size());
    for (size_t i = 0; i < order.size(); ++i)
        order[i] = i;
    sort(order.begin(), order.end(), [&](size_t i, size_t j) {
        return alignmentBetter(alignments[i], alignments[j]);
    });
    vector<size_t> selected;
    for (size_t k : order) {
        const Alignment& cand = alignments[k];
        bool overlaps = false;
        for (size_t s : selected) {
            if (cand.overlapsOnQuery(alignments[s])) {
                overlaps = true;
                break;
            }
        }
        if (!overlaps)
            selected.push_back(k);
    }
    return selected;
}

// ---------------------------------------------------------------------------
// CIGAR counts (M, I, D) and rates over A.
// ---------------------------------------------------------------------------
struct CigarInfo {
    int mismatchCount;
    int insertCount;
    int deleteCount;
};

CigarInfo countCigar(const vector<pair<int, char>>& v) {
    CigarInfo info{0, 0, 0};
    for (const auto& p : v) {
        const int n = p.first;
        const char c = p.second;
        switch (c) {
            case 'X':
                info.mismatchCount += n;
                break;
            case 'I':
                info.insertCount += n;
                break;
            case 'D':
                info.deleteCount += n;
                break;
            case '=':
                break;
            default:
                throw runtime_error(string("Unexpected CIGAR char ") + c);
        }
    }
    return info;
}

// Rates over A (aligned bases on contig). Q = inf when 0.
void ratesAndQ(int M, int I, int D, int A,
               double& mismatchRate, double& insertionRate, double& deletionRate,
               double& mismatchQ, double& insertionQ, double& deletionQ) {
    mismatchRate = (A > 0) ? double(M) / double(A) : 0.;
    insertionRate = (A > 0) ? double(I) / double(A) : 0.;
    deletionRate  = (A > 0) ? double(D) / double(A) : 0.;
    mismatchQ = (M == 0) ? numeric_limits<double>::infinity() : Q(mismatchRate);
    insertionQ = (I == 0) ? numeric_limits<double>::infinity() : Q(insertionRate);
    deletionQ  = (D == 0) ? numeric_limits<double>::infinity() : Q(deletionRate);
}

// ---------------------------------------------------------------------------
// PAF parsing helpers.
// ---------------------------------------------------------------------------
string getCigarString(const vector<string>& tokens) {
    for (size_t i = 12; i < tokens.size(); ++i) {
        const string& t = tokens[i];
        if (t.size() >= 5 && t.substr(0, 5) == "cg:Z:")
            return t.substr(5, string::npos);
    }
    return "";
}

// Get tp:A tag value (P for primary, S for secondary, empty if missing)
string getTpA(const vector<string>& tokens) {
    for (size_t i = 12; i < tokens.size(); ++i) {
        const string& t = tokens[i];
        if (t.size() >= 5 && t.substr(0, 5) == "tp:A:")
            return t.substr(5, string::npos);
    }
    return "";
}

vector<pair<int, char>> parseCigarString(const string& s) {
    vector<pair<int, char>> v;
    size_t i = 0;
    while (i < s.size()) {
        int n = 0;
        for (; i < s.size(); ++i) {
            char c = s[i];
            if (isdigit(c)) {
                n = n * 10 + (c - '0');
            } else {
                v.push_back({n, c});
                ++i;
                break;
            }
        }
    }
    return v;
}

// ---------------------------------------------------------------------------
// Read PAF; store all alignments by contig. No quality/length filtering.
// ---------------------------------------------------------------------------
void read(const string& inputFileName) {
    ifstream file(inputFileName);
    if (!file)
        throw runtime_error("Error opening " + inputFileName);

    string line;
    vector<string> tokens;
    int alignmentCount = 0;

    while (getline(file, line)) {
        if (line.empty())
            continue;
        boost::algorithm::split(tokens, line, boost::algorithm::is_any_of("\t"));
        if (tokens.size() < 12)
            throw runtime_error("Invalid PAF line: expected at least 12 tab-separated fields.");

        const string& contigName = tokens[0];
        const int contigLength = atoi(tokens[1].c_str());
        const int qStart = atoi(tokens[2].c_str());
        const int qEnd = atoi(tokens[3].c_str());
        const string& strand = tokens[4];
        const string& refName = tokens[5];
        const int refLength = atoi(tokens[6].c_str());
        const int rStart = atoi(tokens[7].c_str());
        const int rEnd = atoi(tokens[8].c_str());
        const int matchingBases = atoi(tokens[9].c_str());
        const int alignLen = atoi(tokens[10].c_str());
        const int mapq = atoi(tokens[11].c_str());
        const string cigarStr = getCigarString(tokens);
        const vector<pair<int, char>> cigarData = parseCigarString(cigarStr);
        const string tpA = getTpA(tokens);
        const bool isPrimary = (tpA == "P");

        if (assembledSegments.count(contigName) && assembledSegments[contigName].length != contigLength)
            throw runtime_error("Inconsistent contig length for " + contigName);
        if (!assembledSegments.count(contigName))
            assembledSegments[contigName] = Segment(contigName, contigLength);

        if (referenceSegments.count(refName) && referenceSegments[refName].length != refLength)
            throw runtime_error("Inconsistent reference length for " + refName);
        if (!referenceSegments.count(refName))
            referenceSegments[refName] = Segment(refName, refLength);

        Alignment a;
        a.assembledSegmentPortion = {contigName, qStart, qEnd};
        a.referenceSegmentPortion = {refName, rStart, rEnd};
        a.strand = strand;
        a.matchingBaseCount = matchingBases;
        a.alignmentLength = alignLen;
        a.mappingQuality = mapq;
        a.isPrimary = isPrimary;
        a.cigarData = cigarData;
        a.rawPafLine = line;

        alignmentsByContig[contigName].push_back(a);
        ++alignmentCount;
    }

    cout << "Read " << alignmentCount << " alignments for "
         << alignmentsByContig.size() << " contigs and "
         << referenceSegments.size() << " reference segments." << endl;
}

// ---------------------------------------------------------------------------
// Compute best set globally; build ref -> best alignments for HTML.
// ---------------------------------------------------------------------------
set<pair<string, size_t>> bestSet;  // (contig, index in alignmentsByContig[contig])
map<string, vector<pair<Alignment*, size_t>>> bestByRef;  // ref -> (alignment*, index)

void computeBestAndIndexByRef() {
    bestSet.clear();
    bestByRef.clear();

    for (auto& p : alignmentsByContig) {
        const string& contig = p.first;
        vector<Alignment>& alns = p.second;
        vector<size_t> idx = selectBestPerContig(alns);
        for (size_t i : idx) {
            bestSet.insert({contig, i});
            Alignment* ap = &alns[i];
            bestByRef[ap->referenceSegmentPortion.name].push_back({ap, i});
        }
    }

    // Sort best alignments per ref by reference begin (for HTML).
    for (auto& p : bestByRef) {
        sort(p.second.begin(), p.second.end(), [](const pair<Alignment*, size_t>& a, const pair<Alignment*, size_t>& b) {
            return a.first->referenceSegmentPortion.begin < b.first->referenceSegmentPortion.begin;
        });
    }
}

// ---------------------------------------------------------------------------
// HTML style and helpers.
// ---------------------------------------------------------------------------
void writeStyle(ostream& html) {
    html << R"%(
<style>
    body { font-family: Arial; }
    pre { font-family: courier; }
    p, input { font-size: 16px; }
    h1, h2, h3 { color: DarkSlateBlue; }
    table { border-collapse: collapse; }
    th, td { border: 2px solid MediumSlateBlue; }
    th { font-weight: bold; text-align: center; }
    th.left { text-align: left; }
    td.centered { text-align: center; }
    td.right { text-align: right; }
    a { color: DarkSlateBlue; }
</style>
    )%";
}

void writeAlignmentsTable(
    const Segment& referenceSegment,
    const vector<pair<Alignment*, size_t>>& refBestAlignments,
    ostream& html,
    ostream& csv
) {
    html << "<h4>Best alignments to " << referenceSegment.name << "</h4><table>"
         << "<tr>"
         << "<th colspan=3>Reference"
         << "<th colspan=6>Contig"
         << "<th rowspan=2>Matches"
         << "<th rowspan=2>Align len"
         << "<th rowspan=2>MAPQ"
         << "<th colspan=3>Counts"
         << "<th colspan=4>Rates"
         << "<th colspan=4>Q"
         << "<tr>"
         << "<th>Begin<th>End<th>Len"
         << "<th>Name<th>Length<th>Strand<th>Begin<th>End<th>A"
         << "<th>M<th>I<th>D"
         << "<th>Mismatch<th>Insert<th>Delete<th>Identity"
         << "<th>Mismatch<th>Insert<th>Delete<th>Identity";

    for (const auto& pr : refBestAlignments) {
        const Alignment& a = *pr.first;
        const CigarInfo ci = countCigar(a.cigarData);
        const int A = a.assembledAlignedLength();
        const int L = assembledSegments[a.assembledSegmentPortion.name].length;
        const int refLen = a.referenceSegmentPortion.length();

        double mr, ir, dr, mq, iq, dq;
        ratesAndQ(ci.mismatchCount, ci.insertCount, ci.deleteCount, A, mr, ir, dr, mq, iq, dq);
        const double ident = a.identity();
        const double identQ = (ident >= 1.) ? numeric_limits<double>::infinity() : Q(1. - ident);

        html << "<tr>"
             << "<td class=centered>" << a.referenceSegmentPortion.begin
             << "<td class=centered>" << a.referenceSegmentPortion.end
             << "<td class=centered>" << refLen
             << "<td class=centered>" << a.assembledSegmentPortion.name
             << "<td class=centered>" << L
             << "<td class=centered>" << a.strand
             << "<td class=centered>" << a.assembledSegmentPortion.begin
             << "<td class=centered>" << a.assembledSegmentPortion.end
             << "<td class=centered>" << A
             << "<td class=centered>" << a.matchingBaseCount
             << "<td class=centered>" << a.alignmentLength
             << "<td class=centered>" << a.mappingQuality
             << "<td class=centered>" << ci.mismatchCount
             << "<td class=centered>" << ci.insertCount
             << "<td class=centered>" << ci.deleteCount
             << "<td class=centered>" << scientific << setprecision(2) << mr
             << "<td class=centered>" << scientific << setprecision(2) << ir
             << "<td class=centered>" << scientific << setprecision(2) << dr
             << "<td class=centered>" << fixed << setprecision(4) << ident;
        if (isfinite(mq)) html << "<td class=centered>" << fixed << setprecision(1) << mq;
        else html << "<td class=centered>inf";
        if (isfinite(iq)) html << "<td class=centered>" << fixed << setprecision(1) << iq;
        else html << "<td class=centered>inf";
        if (isfinite(dq)) html << "<td class=centered>" << fixed << setprecision(1) << dq;
        else html << "<td class=centered>inf";
        if (isfinite(identQ)) html << "<td class=centered>" << fixed << setprecision(1) << identQ;
        else html << "<td class=centered>inf";

        csv << referenceSegment.name << ","
            << referenceSegment.length << ","
            << a.referenceSegmentPortion.begin << ","
            << a.referenceSegmentPortion.end << ","
            << refLen << ","
            << a.strand << ","
            << a.assembledSegmentPortion.name << ","
            << L << ","
            << a.assembledSegmentPortion.begin << ","
            << a.assembledSegmentPortion.end << ","
            << A << ","
            << a.matchingBaseCount << ","
            << a.alignmentLength << ","
            << a.mappingQuality << ","
            << ci.mismatchCount << ","
            << ci.insertCount << ","
            << ci.deleteCount << ","
            << scientific << setprecision(6) << mr << ","
            << scientific << setprecision(6) << ir << ","
            << scientific << setprecision(6) << dr << ","
            << fixed << setprecision(4) << ident << ",";
        if (isfinite(mq)) csv << fixed << setprecision(2) << mq;
        else csv << "inf";
        csv << ",";
        if (isfinite(iq)) csv << fixed << setprecision(2) << iq;
        else csv << "inf";
        csv << ",";
        if (isfinite(dq)) csv << fixed << setprecision(2) << dq;
        else csv << "inf";
        csv << ",";
        if (isfinite(identQ)) csv << fixed << setprecision(2) << identQ;
        else csv << "inf";
        csv << "\n";
    }
    html << "</table>";
}

void writeAlignmentsSvg(
    const Segment& referenceSegment,
    const vector<pair<Alignment*, size_t>>& refBestAlignments,
    int pixelsPerMb,
    double redQ,
    double greenQ,
    ostream& html
) {
    const int width = int(pixelsPerMb * (referenceSegment.length / 1e6) + 0.5);
    const int pixelHeight = 8;
    const int verticalSpacing = 2;

    html << "<h4>Best alignments to " << referenceSegment.name << "</h4>"
         << "<table><tr><td>" << referenceSegment.name
         << "<td><svg width=" << width << " height=" << pixelHeight << ">\n"
         << "<rect x='0' y='0' width='" << width << "' height='" << pixelHeight
         << "' style='fill:pink;stroke:none;'/>\n</svg>";

    map<string, vector<Alignment*>> byContig;
    for (const auto& pr : refBestAlignments)
        byContig[pr.first->assembledSegmentPortion.name].push_back(pr.first);

    vector<pair<double, string>> contigOrder;
    for (const auto& p : byContig) {
        double sumW = 0, sumWx = 0;
        for (Alignment* ap : p.second) {
            double w = ap->referenceSegmentPortion.length();
            sumW += w;
            sumWx += w * ap->referenceSegmentPortion.center();
        }
        contigOrder.push_back({sumWx / sumW, p.first});
    }
    sort(contigOrder.begin(), contigOrder.end());

    for (const auto& pr : contigOrder) {
        const string& cname = pr.second;
        const vector<Alignment*>& alns = byContig[cname];
        const int rows = int(alns.size());
        const int height = pixelHeight * rows + verticalSpacing * (rows - 1);
        html << "<tr><td>" << cname << "<td><svg width=" << width << " height=" << height << ">\n";
        for (int i = 0; i < rows; ++i) {
            const Alignment& a = *alns[i];
            const double x = pixelsPerMb * (a.referenceSegmentPortion.begin / 1e6);
            const double w = pixelsPerMb * (a.referenceSegmentPortion.length() / 1e6);
            const int y = i * (pixelHeight + verticalSpacing);
            const CigarInfo ci = countCigar(a.cigarData);
            const int A = a.assembledAlignedLength();
            double mr, ir, dr, mq, iq, dq;
            ratesAndQ(ci.mismatchCount, ci.insertCount, ci.deleteCount, A, mr, ir, dr, mq, iq, dq);
            // Match analysePaf's legend formula: hue = 120 * (mq - redQ) / (greenQ - redQ)
            // This gives: mq=redQ -> hue=0 (red), mq=greenQ -> hue=120 (green), mq>greenQ -> hue>120 -> clamp to 120
            // For 0 mismatches (mq=inf), use a very high Q value to get green
            double mqForHue = isfinite(mq) ? mq : (greenQ + 100.);  // High Q for 0 mismatches -> green
            double hue = 120. * (mqForHue - redQ) / (greenQ - redQ);
            hue = max(0., min(120., hue));
            html << "<rect x='" << x << "' y='" << y << "' width='" << w << "' height='" << pixelHeight
                 << "' style='fill:hsl(" << int(hue) << ",80%,50%);stroke:none;'>"
                 << "<title>Mismatch Q ";
            if (isfinite(mq))
                html << fixed << setprecision(1) << mq << " dB";
            else
                html << "inf (0 mismatches)";
            html << "</title></rect>\n";
        }
        html << "</svg>";
    }
    html << "</table>";
}

// ---------------------------------------------------------------------------
// Write rejected alignments (same CSV columns + reason).
// ---------------------------------------------------------------------------
void writeRejectedCsvHeader(ostream& out) {
    out << "Reference name,Reference length,Reference begin,Reference end,Reference aligned length,"
        << "Strand,Contig name,Contig length,Contig begin,Contig end,A,Matching bases,Alignment length,"
        << "MAPQ,M,I,D,Mismatch rate,Insert rate,Delete rate,Identity,Mismatch Q,Insert Q,Delete Q,Identity Q,Reason\n";
}

void writeRejectedAlignment(const Alignment& a, const string& reason, ostream& out) {
    const CigarInfo ci = countCigar(a.cigarData);
    const int A = a.assembledAlignedLength();
    const int L = assembledSegments[a.assembledSegmentPortion.name].length;
    const int refLen = a.referenceSegmentPortion.length();
    double mr, ir, dr, mq, iq, dq;
    ratesAndQ(ci.mismatchCount, ci.insertCount, ci.deleteCount, A, mr, ir, dr, mq, iq, dq);
    const double ident = a.identity();
    const double identQ = (ident >= 1.) ? numeric_limits<double>::infinity() : Q(1. - ident);

    out << a.referenceSegmentPortion.name << ","
        << referenceSegments[a.referenceSegmentPortion.name].length << ","
        << a.referenceSegmentPortion.begin << ","
        << a.referenceSegmentPortion.end << ","
        << refLen << ","
        << a.strand << ","
        << a.assembledSegmentPortion.name << ","
        << L << ","
        << a.assembledSegmentPortion.begin << ","
        << a.assembledSegmentPortion.end << ","
        << A << ","
        << a.matchingBaseCount << ","
        << a.alignmentLength << ","
        << a.mappingQuality << ","
        << ci.mismatchCount << ","
        << ci.insertCount << ","
        << ci.deleteCount << ","
        << scientific << setprecision(6) << mr << ","
        << scientific << setprecision(6) << ir << ","
        << scientific << setprecision(6) << dr << ","
        << fixed << setprecision(4) << ident << ",";
    if (isfinite(mq)) out << fixed << setprecision(2) << mq; else out << "inf";
    out << ",";
    if (isfinite(iq)) out << fixed << setprecision(2) << iq; else out << "inf";
    out << ",";
    if (isfinite(dq)) out << fixed << setprecision(2) << dq; else out << "inf";
    out << ",";
    if (isfinite(identQ)) out << fixed << setprecision(2) << identQ; else out << "inf";
    out << "," << reason << "\n";
}

// ---------------------------------------------------------------------------
// Main analysis: best-only CSV/HTML, rejected file.
// ---------------------------------------------------------------------------
void analyze(
    int pixelsPerMb,
    double redQ,
    double greenQ,
    const string& outputFileBaseName
) {
    computeBestAndIndexByRef();

    const string csvPath = outputFileBaseName + ".csv";
    const string htmlPath = outputFileBaseName + ".html";
    const string rejectedPath = outputFileBaseName + "_rejected.csv";

    ofstream csv(csvPath);
    csv << "Reference name,Reference length,Reference begin,Reference end,Reference aligned length,"
        << "Strand,Contig name,Contig length,Contig begin,Contig end,A,Matching bases,Alignment length,"
        << "MAPQ,M,I,D,Mismatch rate,Insert rate,Delete rate,Identity,Mismatch Q,Insert Q,Delete Q,Identity Q\n";

    ofstream html(htmlPath);
    html << "<!DOCTYPE html><html><head><meta charset='UTF-8'><title>Best alignments</title>";
    writeStyle(html);
    html << "</head><body><h1>Best alignments only</h1>"
         << "<p>pafAnalyzer v" << version << ". "
         << "Scale: " << pixelsPerMb << " px/Mb. "
         << "Mismatch Q: &le;" << redQ << " red, &ge;" << greenQ << " green.</p>";

    // Q color legend
    html << "<table><tr><td>&le;" << redQ;
    const int nq = 10;
    for (int i = 1; i < nq; ++i) {
        double qv = redQ + double(i) * (greenQ - redQ) / nq;
        html << "<td>" << fixed << setprecision(1) << qv;
    }
    html << "<td>&ge;" << greenQ << "<tr><td style='background-color:red'>&nbsp;";
    for (int i = 1; i < nq; ++i) {
        double qv = redQ + double(i) * (greenQ - redQ) / nq;
        double hue = 120. * (qv - redQ) / (greenQ - redQ);
        html << "<td style='background-color:hsl(" << int(hue) << ",80%,50%)'>&nbsp;";
    }
    html << "<td style='background-color:green'>&nbsp;</table>";

    vector<pair<int, string>> refOrder;
    for (const auto& p : referenceSegments)
        refOrder.push_back({p.second.length, p.second.name});
    sort(refOrder.begin(), refOrder.end(), greater<pair<int, string>>());

    // Accumulators for average/median stats (best alignments only).
    uint64_t totalMatchingBaseCount = 0;
    uint64_t totalAlignmentLength = 0;
    uint64_t totalMismatchCount = 0;
    uint64_t totalInsertCount = 0;
    uint64_t totalDeleteCount = 0;
    uint64_t totalAlignedBases = 0;  // sum of A (aligned bases on contig)

    for (const auto& pr : refOrder) {
        const string& refName = pr.second;
        const Segment& refSeg = referenceSegments[refName];
        auto it = bestByRef.find(refName);
        if (it == bestByRef.end() || it->second.empty())
            continue;

        const vector<pair<Alignment*, size_t>>& bestAlns = it->second;

        html << "<h2>Reference " << refSeg.name << "</h2>"
             << "<p>Length " << refSeg.length << ", " << bestAlns.size() << " best alignment(s).</p>";
        writeAlignmentsSvg(refSeg, bestAlns, pixelsPerMb, redQ, greenQ, html);
        writeAlignmentsTable(refSeg, bestAlns, html, csv);

        // Accumulate stats for best alignments.
        for (const auto& pr2 : bestAlns) {
            const Alignment& a = *pr2.first;
            const CigarInfo ci = countCigar(a.cigarData);
            const int A = a.assembledAlignedLength();
            const double ident = a.identity();
            double mr, ir, dr, mq, iq, dq;
            ratesAndQ(ci.mismatchCount, ci.insertCount, ci.deleteCount, A, mr, ir, dr, mq, iq, dq);

            totalMatchingBaseCount += a.matchingBaseCount;
            totalAlignmentLength += a.alignmentLength;
            totalMismatchCount += ci.mismatchCount;
            totalInsertCount += ci.insertCount;
            totalDeleteCount += ci.deleteCount;
            totalAlignedBases += A;

        }
    }

    // Calculate averages (weighted by alignment lengths / aligned bases).
    const double averageIdentity = totalAlignmentLength > 0
        ? double(totalMatchingBaseCount) / double(totalAlignmentLength)
        : 0.0;
    const double averageMismatchRate = totalAlignedBases > 0
        ? double(totalMismatchCount) / double(totalAlignedBases)
        : 0.0;
    const double averageInsertRate = totalAlignedBases > 0
        ? double(totalInsertCount) / double(totalAlignedBases)
        : 0.0;
    const double averageDeleteRate = totalAlignedBases > 0
        ? double(totalDeleteCount) / double(totalAlignedBases)
        : 0.0;
    const double globalErrorRate = totalAlignedBases > 0
        ? double(totalMismatchCount + totalInsertCount + totalDeleteCount) / double(totalAlignedBases)
        : 0.0;

    // Calculate Q values for averages.
    const double perfectRate = 1.e-7;
    const double averageIdentityQ = Q(max(1. - averageIdentity, perfectRate));
    const double averageMismatchQ = Q(max(averageMismatchRate, perfectRate));
    const double averageInsertQ = Q(max(averageInsertRate, perfectRate));
    const double averageDeleteQ = Q(max(averageDeleteRate, perfectRate));

    // Write stats TSV.
    const string statsPath = outputFileBaseName + "_stats.tsv";
    ofstream statsTsv(statsPath);
    statsTsv << "Metric\tStatistic\tValue\tQ_value\n";
    statsTsv << "Identity\tAverage\t" << fixed << setprecision(6) << averageIdentity
             << "\t" << fixed << setprecision(2) << averageIdentityQ << "\n";
    statsTsv << "Mismatch_rate\tAverage\t" << scientific << setprecision(6) << averageMismatchRate
             << "\t" << fixed << setprecision(2) << averageMismatchQ << "\n";
    statsTsv << "Insert_rate\tAverage\t" << scientific << setprecision(6) << averageInsertRate
             << "\t" << fixed << setprecision(2) << averageInsertQ << "\n";
    statsTsv << "Delete_rate\tAverage\t" << scientific << setprecision(6) << averageDeleteRate
             << "\t" << fixed << setprecision(2) << averageDeleteQ << "\n";
    statsTsv << "Global_error_rate\tAverage\t" << scientific << setprecision(6) << globalErrorRate
             << "\t" << fixed << setprecision(2) << Q(max(globalErrorRate, perfectRate)) << "\n";

    // Write summary tables to HTML.
    html <<
        "<h2>Averages (best alignments only)</h2>"
        "<table>"
        "<tr><td>Average identity<td class=centered>" << fixed << setprecision(4) << averageIdentity
        << "<tr><td>Average mismatch rate<td class=centered>" << scientific << setprecision(2) << averageMismatchRate
        << "<tr><td>Average insert rate<td class=centered>" << scientific << setprecision(2) << averageInsertRate
        << "<tr><td>Average delete rate<td class=centered>" << scientific << setprecision(2) << averageDeleteRate
        << "<tr><td>Average identity Q<td class=centered>" << fixed << setprecision(1) << averageIdentityQ
        << "<tr><td>Average mismatch rate Q<td class=centered>" << fixed << setprecision(1) << averageMismatchQ
        << "<tr><td>Average insert rate Q<td class=centered>" << fixed << setprecision(1) << averageInsertQ
        << "<tr><td>Average delete rate Q<td class=centered>" << fixed << setprecision(1) << averageDeleteQ
        << "</table>"
        "</body></html>";

    cout << "Average identity " << fixed << setprecision(4) << averageIdentity << endl;
    cout << "Average mismatch rate " << scientific << setprecision(2) << averageMismatchRate << endl;
    cout << "Average insert rate " << scientific << setprecision(2) << averageInsertRate << endl;
    cout << "Average delete rate " << scientific << setprecision(2) << averageDeleteRate << endl;
    cout << "Average identity Q " << fixed << setprecision(1) << averageIdentityQ << endl;
    cout << "Average mismatch Q " << fixed << setprecision(1) << averageMismatchQ << endl;
    cout << "Average insert Q " << fixed << setprecision(1) << averageInsertQ << endl;
    cout << "Average delete Q " << fixed << setprecision(1) << averageDeleteQ << endl;
    csv.close();
    html.close();

    // Rejected alignments
    ofstream rej(rejectedPath);
    writeRejectedCsvHeader(rej);
    int rejectedCount = 0;
    for (const auto& p : alignmentsByContig) {
        const string& contig = p.first;
        const vector<Alignment>& alns = p.second;
        for (size_t i = 0; i < alns.size(); ++i) {
            if (bestSet.count({contig, i}))
                continue;
            writeRejectedAlignment(alns[i], "not_selected", rej);
            ++rejectedCount;
        }
    }
    rej.close();

    size_t bestCount = bestSet.size();
    cout << "Wrote " << bestCount << " best alignment(s) to " << csvPath << " and " << htmlPath << ".\n"
         << "Wrote " << rejectedCount << " rejected alignment(s) to " << rejectedPath << ".\n"
         << "Wrote stats to " << statsPath << "." << endl;
}

// ---------------------------------------------------------------------------
// Main
// ---------------------------------------------------------------------------
int main(int argc, char** argv) {
    CLI::App app{"pafAnalyzer: best alignment(s) per contig from PAF."};

    string inputPath;
    app.add_option("-i,--input", inputPath, "Input PAF file.")->required();

    string outputBase;
    app.add_option("-o,--output", outputBase, "Output base path (-> .csv, .html, _rejected.csv).")->required();

    int pixelsPerMb = 5;
    app.add_option("-p,--pixelsPerMb", pixelsPerMb,
                   "Pixels per Mb for HTML rendering (default: 5).");

    double redQ = 20.;
    app.add_option("--redQ", redQ, "Red color threshold for mismatch Q.");

    double greenQ = 50.;
    app.add_option("--greenQ", greenQ, "Green color threshold for mismatch Q.");

    try {
        app.parse(argc, argv);
        read(inputPath);
        analyze(pixelsPerMb, redQ, greenQ, outputBase);
    } catch (const CLI::ParseError& e) {
        return app.exit(e);
    } catch (const exception& e) {
        cerr << e.what() << endl;
        return 1;
    }
    return 0;
}
