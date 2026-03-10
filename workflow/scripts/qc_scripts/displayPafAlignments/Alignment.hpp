#pragma once

#include "Cigar.hpp"

#include <iosfwd>
#include <string>
#include <utility>
#include <vector>
using std::ostream;
using std::pair;
using std::string;
using std::vector;


class Sequence;
class Sequences;


// This describes a range of a segment stored in a FASTA file.
class SegmentRange {
public:
    string name;
    int begin;
    int end;
    int length() const
    {
        return end - begin;
    }
    int center() const
    {
        return (end + begin) / 2;
    }

    SegmentRange() {}
    SegmentRange(const string& name, int begin, int end);
};



// An alignment stored in a PAF file.
class Alignment {
public:

    SegmentRange assembledSegmentRange;
    SegmentRange referenceSegmentRange;
    int strand; // 1 or -1 (1 = '+' = no reverse complement, -1 = '-' = reverse complement).
    int quality;
    Cigar cigar;

    // The 0-based line number of the line in the input PAF file
    // that this alignment was obtained from.
    int lineNumber;

    int assembledLength() const
    {
        return assembledSegmentRange.length();
    }

    int referenceLength() const
    {
        return referenceSegmentRange.length();
    }

    // Construct from a line of the PAF file.
    Alignment(const string&, int lineNumber);

    // The alignment length as obtained from the PAF file.
    int alignmentLength;

    // Write the alignment.
    void write(
        ostream& html,
        ostream& csv,
        const Sequences& assembly,
        const Sequences& reference,
        int identicalLengthThreshold,
        int flankingBaseCount) const;
private:

    // Simple output of the alignment on three long lines.
    void write0(
        ostream& html,
        const Sequence& assembledSequence,
        const Sequence& referenceSequence) const;

    // Output each locus separately.
    void write1(
        ostream& html,
        const Sequences& assembly,
        const Sequences& reference,
        const Sequence& assembledSequence,
        const Sequence& referenceSequence,
        int identicalLengthThreshold,
        int flankingBaseCount) const;
    static void stealFlankingBases(
        vector<Cigar>& loci,
        int flankingBaseCount
        );

    // Write Cigar details.
    void write2(
        ostream& html,
        ostream& csv) const;

    // Return the reverse complement.
    static char complement(char);

};

