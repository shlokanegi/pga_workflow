#pragma once

#include <string>
#include <utility>
#include <vector>
#include <utility>
using std::pair;
using std::string;
using std::vector;


class CigarItem {
public:
    char c;
    int n;

    CigarItem(char c, int n) : c(c), n(n) {}

    // Return true if this is along identical ('=') CIGAR item.
    bool isLongIdentical(int identicalLengthThreshold) const;
};


// A CIGAR string from a PAF file created with minimap2
// using the --eqx option.
// This only allows the following CIGAR characters: =, X, I, D
class Cigar {
public:
    vector<CigarItem> cigarItems;

    Cigar() {}
    Cigar(const vector<string>& tokens);

    void reverse();

    // Split the CIGAR string into loci containing I, D, X, and short =,
    // separated by long =.
    vector<Cigar> split(int lengthThreshold) const;

    int assembledLength() const;
    int referenceLength() const;

    int matchCount() const;
    int mismatchCount() const;
    int insertionCount() const;
    int deletionCount() const;

private:
    static string getCigarString(const vector<string>& tokens);
};
