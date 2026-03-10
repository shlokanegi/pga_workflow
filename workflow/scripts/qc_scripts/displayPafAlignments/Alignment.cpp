#include "Alignment.hpp"
#include "Cigar.hpp"
#include "Sequence.hpp"

#include <boost/algorithm/string.hpp>

#include <iomanip>
#include <iostream>
#include <cmath>
#include <stdexcept>
using namespace std;



SegmentRange::SegmentRange(const string& name, int begin, int end) :
    name(name), begin(begin), end(end)
{}



// Construct an Alignment from a line of the PAF file.
// See here for a description of the format:
// https://lh3.github.io/minimap2/minimap2.html
Alignment::Alignment(const string& line, int lineNumber) :
    lineNumber(lineNumber)
{

    // Parse the line into tab-separated tokens.
    vector<string> tokens;
    boost::algorithm::split(tokens, line, boost::algorithm::is_any_of("\t"));

    /// There must be at least 12 tokens.
    if(tokens.size() < 12) {
        throw runtime_error("Invalid line in input PAF file. expected at least 12 "
            "tab separated tokens.");
    }

    // Assembled segment range.
    const string& assembledName = tokens[0];
    const int assembledBegin = atoi(tokens[2].c_str());
    const int assembledEnd = atoi(tokens[3].c_str());
    assembledSegmentRange = SegmentRange(assembledName, assembledBegin, assembledEnd);

    const string& strandString = tokens[4];
    if(strandString == "+") {
        strand = 1;
    } else if(strandString == "-") {
        strand = -1;
    } else {
        throw runtime_error("Invalid strand " + strandString);
    }

    // Reference segment range.
    const string& referenceName = tokens[5];
    const int referenceBegin = atoi(tokens[7].c_str());
    const int referenceEnd = atoi(tokens[8].c_str());
    referenceSegmentRange = SegmentRange(referenceName, referenceBegin, referenceEnd);

    quality = atoi(tokens[11].c_str());

    cigar = Cigar(tokens);

    alignmentLength = atoi(tokens[10].c_str());

    // The CIGAR string in the PAF file if stored in reference order,
    // but we will be processing it in assembly order.
    // If the alignment is on the minus strand, reverse the CIGAR string
    // to make it in assembly order.
    if(strand == -1) {
        cigar.reverse();
    }
}



void Alignment::write(
    ostream& html,
    ostream& csv,
    const Sequences& assembly,
    const Sequences& reference,
    int identicalLengthThreshold,
    int flankingBaseCount) const
{

    // Find the assembled sequence for this alignment.
    auto itAssembled = assembly.sequenceMap.find(assembledSegmentRange.name);
    if(itAssembled == assembly.sequenceMap.end()) {
        throw runtime_error(assembledSegmentRange.name + " is not in the assembly.");
    }

    // Find the reference sequence for this alignment.
    auto itReference = reference.sequenceMap.find(referenceSegmentRange.name);
    if(itReference == reference.sequenceMap.end()) {
        throw runtime_error(referenceSegmentRange.name + " is not in the reference.");
    }

    // Call the lower level function.
    const Sequence& assembledSequence = assembly.sequences[itAssembled->second];
    const Sequence& referenceSequence = reference.sequences[itReference->second];
    // write0(html, assembledSequence, referenceSequence);
    write1(html,
        assembly, reference,
        assembledSequence, referenceSequence,
        identicalLengthThreshold, flankingBaseCount);
    write2(html, csv);
}



// Return the reverse complement.
char Alignment::complement(char c)
{
    switch(c) {
    case 'A': return 'T';
    case 'C': return 'G';
    case 'G': return 'C';
    case 'T': return 'A';
    case 'N': return 'N';
    case 'a': return 'T';
    case 'c': return 'G';
    case 'g': return 'C';
    case 't': return 'A';
    case 'n': return 'N';
    default:
        throw runtime_error("Invalid base character " + to_string(int(c)) + " (" + string(c, 1) + ").");
    }
}



// Simple output of the alignment on three long lines.
void Alignment::write0(
    ostream& html,
    const Sequence& assembledSequence,
    const Sequence& referenceSequence) const
{
    html << "<pre>";



    // The first line contains reference sequence.
    int referencePosition = (strand == 1) ? referenceSegmentRange.begin : referenceSegmentRange.end - 1;
    for(const CigarItem& cigarItem: cigar.cigarItems) {
        switch(cigarItem.c) {
        case '=':
        case 'X':
        case 'D':
            {
                for(int i=0; i<cigarItem.n; i++) {
                    char base = referenceSequence.sequence[referencePosition];
                    if(strand == -1) {
                        base = complement(base);
                    }
                    html << base;
                    referencePosition += strand;
                }
            }
            break;
        case 'I':
            {
                for(int i=0; i<cigarItem.n; i++) {
                    html << '-';
                }
            }
            break;
        default:
            throw runtime_error("Invalid CIGAR character.");
        }
    }
    html << "\n";

    // Sanity check on the reference position.
    if(strand == 1) {
        if(referencePosition != referenceSegmentRange.end) {
            throw runtime_error("Reference position mismatch.");
        }
    } else {
        if(referencePosition != referenceSegmentRange.begin-1) {
            throw runtime_error("Reference position mismatch.");
        }
    }



    // The second line contains CIGAR characters.
    for(const CigarItem& cigarItem: cigar.cigarItems) {
        for(int i=0; i<cigarItem.n; i++) {
            html << cigarItem.c;
        }
    }
    html << "\n";



    // The third line contains assembled sequence.
    int assembledPosition = assembledSegmentRange.begin;
    for(const CigarItem& cigarItem: cigar.cigarItems) {
        switch(cigarItem.c) {
        case '=':
        case 'X':
        case 'I':
            {
                for(int i=0; i<cigarItem.n; i++) {
                    char base = assembledSequence.sequence[assembledPosition];
                    html << base;
                    assembledPosition++;
                }
            }
            break;
        case 'D':
            for(int i=0; i<cigarItem.n; i++) {
                html << '-';
            }
            break;
        default:
            throw runtime_error("Invalid CIGAR character.");
        }
    }
    html << "\n";

    // Sanity check on the assembled position.
    if(assembledPosition != assembledSegmentRange.end) {
        throw runtime_error("Assembled position mismatch.");
    }



    html << "</pre>";
}



// Write Cigar details.
void Alignment::write2(
    ostream& html,
    ostream& csv) const
{
    html <<
        "<h2>Cigar details</h2>"
        "<table><tr>"
        "<th>Alignment<br>position"
        "<th>Reference<br>position"
        "<th>Assembled<br>position"
        "<th>Cigar";

    // Initialize positions.
    int alignmentPosition = 0;
    int referencePosition = (strand == 1) ? referenceSegmentRange.begin : referenceSegmentRange.end - 1;
    int assembledPosition = assembledSegmentRange.begin;

    for(const CigarItem& cigarItem: cigar.cigarItems) {
        for(int i=0; i<cigarItem.n; i++) {
            switch(cigarItem.c) {
            case '=':
                ++alignmentPosition;
                referencePosition += strand;
                ++assembledPosition;
                break;
            case 'X':
                html <<
                    "<tr>"
                    "<td class=centered>" << alignmentPosition <<
                    "<td class=centered>" << referencePosition <<
                    "<td class=centered>" << assembledPosition <<
                    "<td class=centered>X";
                csv <<
                    lineNumber << "," <<
                    assembledSegmentRange.name << "," <<
                    referenceSegmentRange.name << "," <<
                    alignmentPosition << "," <<
                    referencePosition << "," <<
                    assembledPosition << "," <<
                    "X\n";
                ++alignmentPosition;
                referencePosition += strand;
                ++assembledPosition;
                break;
            case 'D':
                html <<
                    "<tr>"
                    "<td class=centered>" << alignmentPosition <<
                    "<td class=centered>" << referencePosition <<
                    "<td class=centered>" << assembledPosition <<
                    "<td class=centered>D";
                csv <<
                    lineNumber << "," <<
                    assembledSegmentRange.name << "," <<
                    referenceSegmentRange.name << "," <<
                    alignmentPosition << "," <<
                    referencePosition << "," <<
                    assembledPosition << "," <<
                    "D\n";
                ++alignmentPosition;
                referencePosition += strand;
                break;
            case 'I':
                html <<
                    "<tr>"
                    "<td class=centered>" << alignmentPosition <<
                    "<td class=centered>" << referencePosition <<
                    "<td class=centered>" << assembledPosition <<
                    "<td class=centered>I";
                csv <<
                    lineNumber << "," <<
                    assembledSegmentRange.name << "," <<
                    referenceSegmentRange.name << "," <<
                    alignmentPosition << "," <<
                    referencePosition << "," <<
                    assembledPosition << "," <<
                    "I\n";
                ++alignmentPosition;
                ++assembledPosition;
                break;

            default:
                throw runtime_error("Invalid CIGAR character.");
            }
        }
    }

    html << "</table>";

    // Sanity check on the assembled position.
    if(assembledPosition != assembledSegmentRange.end) {
        throw runtime_error("Assembled position mismatch.");
    }

    // Sanity check on the reference position.
    if(strand == 1) {
        if(referencePosition != referenceSegmentRange.end) {
            throw runtime_error("Reference position mismatch.");
        }
    } else {
        if(referencePosition != referenceSegmentRange.begin-1) {
            throw runtime_error("Reference position mismatch.");
        }
    }
}



// Output each locus separately.
void Alignment::write1(
    ostream& html,
    const Sequences& assembly,
    const Sequences& reference,
    const Sequence& assembledSequence,
    const Sequence& referenceSequence,
    int identicalLengthThreshold,
    int flankingBaseCount) const
{

#if 0
    html << "<h2>CIGAR string before splitting</h2><p>";
    for(const CigarItem& cigarItem: cigar.cigarItems) {
        html << "<br>" << cigarItem.n << " " << cigarItem.c;
    }
#endif

    // Split the alignment into loci.
    vector<Cigar> loci = cigar.split(identicalLengthThreshold);

#if 0
    html << "<h2>CIGAR string after splitting into loci</h2><p>";
    for(const Cigar& locus: loci) {
        html << "<br>";
        for(const CigarItem& cigarItem: locus.cigarItems) {
            html << cigarItem.n << " " << cigarItem.c << ", ";
        }
    }
#endif

    stealFlankingBases(loci, flankingBaseCount);

#if 0
    html << "<h2>CIGAR string after splitting into loci and stealing flanking bases</h2><p>";
    for(const Cigar& locus: loci) {
        html << "<br>";
        for(const CigarItem& cigarItem: locus.cigarItems) {
            html << cigarItem.n << " " << cigarItem.c << ", ";
        }
    }
#endif



    // Header and table of aligned regions.
    html << "<h2>Alignment of " << assembledSegmentRange.name << " with " <<
        referenceSegmentRange.name << "</h2>"
        "<h3>Aligned regions</h3>"
        "<table>"
        "<tr><th>Name<th>Total<br>Length<th>Alignment<br>begin<th>Alignment<br>end<th>Aligned<br>Length"
        "<tr><th class=left>" << assembledSegmentRange.name <<
        "<td class=centered>" << assembly.getSequence(assembledSegmentRange.name).length() <<
        "<td class=centered>" << assembledSegmentRange.begin <<
        "<td class=centered>" << assembledSegmentRange.end <<
        "<td class=centered>" << assembledSegmentRange.length() <<
        "<tr><th class=left>" << referenceSegmentRange.name <<
        "<td class=centered>" << reference.getSequence(referenceSegmentRange.name).length() <<
        "<td class=centered>" << referenceSegmentRange.begin <<
        "<td class=centered>" << referenceSegmentRange.end <<
        "<td class=centered>" << referenceSegmentRange.length() <<
        "</table>";


    // Alignment summary table.
    html <<
        "<h3>Alignment summary</h3>"
        "<table>"
        "<tr title='Zero-based line number in input PAF file'>"
        "<th class=left>Line number<td class=centered>" << lineNumber <<
        "<tr><th class=left>Quality<td class=centered>" << quality <<
        "<tr><th class=left>Strand<td class=centered>" <<
        (strand == 1 ? "+" : "-")  <<
        "<tr><th class=left>Assembly aligned length<td class=centered>" << assembledSegmentRange.length() <<
        "<tr><th class=left>Reference aligned length<td class=centered>" << referenceSegmentRange.length() <<
        "<tr><th class=left>Alignment length<td class=centered>" << alignmentLength <<
        "</table>";



    // Alignment statistics.
    const int matchCount = cigar.matchCount();
    const int mismatchCount = cigar.mismatchCount();
    const int insertionCount = cigar.insertionCount();
    const int deletionCount = cigar.deletionCount();
    if(matchCount + mismatchCount + insertionCount + deletionCount != alignmentLength) {
        throw runtime_error("Alignment length mismatch.");
    }
    const double matchFraction = double(matchCount) / double(alignmentLength);
    const double mismatchFraction = double(mismatchCount) / double(alignmentLength);
    const double insertionFraction = double(insertionCount) / double(alignmentLength);
    const double deletionFraction = double(deletionCount) / double(alignmentLength);
    html <<
        "<h3>Alignment statistics</h3>"
        "<table>"
        "<tr><th><th class=centered>Bases<th class=centered>Fraction"
        "<th class=centered>Q<br>(dB)"

        "<tr><th class=left>Match"
        "<td class=centered>" << matchCount<<
        "<td class=centered title='Alignment identity'>" << matchFraction <<
        "<td class=centered>";
    if(matchFraction == 1.) {
        html << "&infin;";
    } else {
        html << fixed << setprecision(1) << -10. * log10(1. - matchFraction);
    }

    html <<
        "<tr><th class=left>Mismatch"
        "<td class=centered>" << mismatchCount <<
        "<td class=centered>";
    if(mismatchFraction != 0.) {
        html << scientific << setprecision(2);
    } else {
        html << fixed << setprecision(0);
    }
    html << mismatchFraction;
    html << "<td class=centered>";
    if(mismatchFraction == 0.) {
        html << "&infin;";
    } else {
        html << fixed << setprecision(1) << -10. * log10(mismatchFraction);
    }

    html <<
        "<tr><th class=left>Insertion"
        "<td class=centered>" << insertionCount <<
        "<td class=centered>";
    if(insertionFraction != 0.) {
        html << scientific << setprecision(2);
    } else {
        html << fixed << setprecision(0);
    }
    html << insertionFraction;
    html << "<td class=centered>";
    if(insertionFraction == 0.) {
        html << "&infin;";
    } else {
        html << fixed << setprecision(1) << -10. * log10(insertionFraction);
    }

    html <<
        "<tr><th class=left>Deletion"
        "<td class=centered>" << deletionCount <<
        "<td class=centered>";
    if(deletionFraction != 0.) {
        html << scientific << setprecision(2);
    } else {
        html << fixed << setprecision(0);
    }
    html << deletionFraction;
    html << "<td class=centered>";
    if(deletionFraction == 0.) {
        html << "&infin;";
    } else {
        html << fixed << setprecision(1) << -10. * log10(deletionFraction);
    }

    html << "</table>";



    // Now write alignment details , one locus at a time.
    html << "<h3>Alignment details</h3>";
    int referencePosition = (strand == 1) ? referenceSegmentRange.begin : referenceSegmentRange.end - 1;
    int assembledPosition = assembledSegmentRange.begin;
    for(const Cigar& locus: loci) {

        // Simple case of a locus consisting of a single '='.
        if(locus.cigarItems.size() == 1) {
            const CigarItem& cigarItem = locus.cigarItems.front();
            if(cigarItem.c == '=') {
                html <<
                    "<p><table>"
                    "<tr><th><th>Begin<th>End<th class=left>" << cigarItem.n << " identical bases"
                    "<tr><th class=left>Reference<td class=centered>" <<
                    referencePosition << "<td class=centered>" << referencePosition + strand * cigarItem.n <<
                    "<td rowspan=2 style='font-family:monospace'>";
                copy(
                    assembledSequence.sequence.begin() + assembledPosition,
                    assembledSequence.sequence.begin() + assembledPosition + cigarItem.n,
                    ostream_iterator<char>(html));
                html << "<tr><th class=left>Assembled<td class=centered>" <<
                    assembledPosition << "<td class=centered>" << assembledPosition + cigarItem.n;
                referencePosition += strand * cigarItem.n;
                assembledPosition += cigarItem.n;
                html << "</table>";
            }
            continue;
        }



        // This is a non-trivial locus.
        // Display it on 3 lines.
        // The first line shows reference sequence.
        // The second line shows CIGAR characters.
        // The third line shows assembled sequence.
        html <<
            "<p><table>"
            "<tr><th><th>Begin<th>End<th>Alignment";


        // The first line contains reference sequence.
        html << "<tr><th class=left>Reference<td  class=centered>" <<
        referencePosition << "<td class=centered>" << referencePosition + strand * locus.referenceLength() <<
            "<td style='font-family:monospace'>";
        for(const CigarItem& cigarItem: locus.cigarItems) {
            switch(cigarItem.c) {
            case '=':
            case 'X':
            case 'D':
                {
                    for(int i=0; i<cigarItem.n; i++) {
                        char base = referenceSequence.sequence[referencePosition];
                        if(strand == -1) {
                            base = complement(base);
                        }
                        html << base;
                        referencePosition += strand;
                    }
                }
                break;
            case 'I':
                {
                    for(int i=0; i<cigarItem.n; i++) {
                        html << '-';
                    }
                }
                break;
            default:
                throw runtime_error("Invalid CIGAR character.");
            }
        }
        html << "\n";

        // The second line contains CIGAR characters.
        html << "<tr><th class=left>CIGAR<td><td><td style='font-family:monospace'>";
        for(const CigarItem& cigarItem: locus.cigarItems) {
            for(int i=0; i<cigarItem.n; i++) {
                if(cigarItem.c != '=') {
                    html << "<span style='background-color:Pink'>";
                }
                html << cigarItem.c;
                if(cigarItem.c != '=') {
                    html << "</span>";
                }
            }
        }
        html << "\n";

        // The third line contains assembled sequence.
        html << "<tr><th class=left>Assembled<td  class=centered>" <<
            assembledPosition << "<td  class=centered>" << assembledPosition + locus.assembledLength() <<
            "<td style='font-family:monospace'>";
        for(const CigarItem& cigarItem: locus.cigarItems) {
            switch(cigarItem.c) {
            case '=':
            case 'X':
            case 'I':
                {
                    for(int i=0; i<cigarItem.n; i++) {
                        char base = assembledSequence.sequence[assembledPosition];
                        html << base;
                        assembledPosition++;
                    }
                }
                break;
            case 'D':
                for(int i=0; i<cigarItem.n; i++) {
                    html << '-';
                }
                break;
            default:
                throw runtime_error("Invalid CIGAR character.");
            }
        }
        html << "</table>";

        // referencePosition += strand * locus.referenceLength();
        // assembledPosition += locus.assembledLength();
    }



    // Sanity check on the assembled position.
    if(assembledPosition != assembledSegmentRange.end) {
        throw runtime_error("Assembled position mismatch.");
    }

    // Sanity check on the reference position.
    if(strand == 1) {
        if(referencePosition != referenceSegmentRange.end) {
            throw runtime_error("Reference position mismatch.");
        }
    } else {
        if(referencePosition != referenceSegmentRange.begin-1) {
            throw runtime_error("Reference position mismatch.");
        }
    }
}



void Alignment::stealFlankingBases(
    vector<Cigar>& loci,
    int flankingBaseCount
    )
{
    // Each locus steals identical flanking bases from adjacent identical loci.
    // This can leave some identical loci empty. These will be cleaned up later.
    for(int i=0; i<loci.size(); i++) {
        Cigar& locus = loci[i];

        // If this is an identical locus, skip it.
        if(locus.cigarItems.size() == 1 and locus.cigarItems.back().c == '=') {
            continue;
        }

        // Steal flanking bases from the left, if possible.
        if(i > 0) {
            Cigar& previousLocus = loci[i - 1];
            if(previousLocus.cigarItems.size() == 1 and previousLocus.cigarItems.back().c == '=') {
                int& previousLocusLength = previousLocus.cigarItems.back().n;
                const int stealCount = min(previousLocusLength, flankingBaseCount);
                previousLocusLength -= stealCount;
                if(locus.cigarItems.front().c == '=') {
                    locus.cigarItems.front().n += stealCount;
                } else {
                    locus.cigarItems.insert(locus.cigarItems.begin(), CigarItem('=', stealCount));
                }
            }
        }

        // Steal flanking bases from the right, if possible.
        if(i < loci.size() - 1) {
            Cigar& nextLocus = loci[i + 1];
            if(nextLocus.cigarItems.size() == 1 and nextLocus.cigarItems.back().c == '=') {
                int& nextLocusLength = nextLocus.cigarItems.back().n;
                const int stealCount = min(nextLocusLength, flankingBaseCount);
                nextLocusLength -= stealCount;
                if(locus.cigarItems.back().c == '=') {
                    locus.cigarItems.back().n += stealCount;
                } else {
                    locus.cigarItems.push_back(CigarItem('=', stealCount));
                }
            }
        }
    }

    // If any empty identical loci are left, we have to remove them here,
    // and collapse the adjacent loci, if appropriate.
    for(const Cigar& locus: loci) {
        if(locus.cigarItems.size() == 1 and
            locus.cigarItems.front().c == '=' and
            locus.cigarItems.front().n == 0) {
            throw runtime_error("Empty locus needs to be removed.");
        }
    }

}

