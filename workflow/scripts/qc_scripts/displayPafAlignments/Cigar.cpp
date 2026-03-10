#include "Cigar.hpp"

#include <algorithm>
#include <stdexcept>
using namespace std;



Cigar::Cigar(const vector<string>& tokens)
{
    const string cigarString = getCigarString(tokens);

    string::size_type i = 0;
    while(i < cigarString.size()) {

        int n = 0;
        for(; i < cigarString.size(); ++i) {
            const char c = cigarString[i];
            if(std::isdigit(c)) {
                n *= 10;
                n += (c - '0');
            } else {

                const bool isValidCharacter = (c=='=' or c=='X' or c=='I' or c=='D');
                if(not isValidCharacter) {
                    throw runtime_error("Unexpected character in CIGAR string: " + string(1, c));
                }

                cigarItems.push_back(CigarItem(c, n));
                break;
            }
        }
        i++;
    }
}



// Given the tokens in a line, find the cigar string.
// It is an unknown column after the first 12 columns,
// and begins with "cg:Z:"
string Cigar::getCigarString(const vector<string>& tokens)
{
    for(uint64_t i=12; i<tokens.size(); i++) {
        const string& token = tokens[i];
        if(token.size() < 5) {
            continue;
        }
        if(token.substr(0,5) != "cg:Z:") {
            continue;
        }
        return token.substr(5, string::npos);
    }

    // We did not find a CIGAR string in any of the tokens.
    return "";
}



void Cigar::reverse()
{
    std::reverse(cigarItems.begin(), cigarItems.end());
}



// Split the CIGAR string into loci containing I, D, X, and short =,
// separated by long =.
vector<Cigar> Cigar::split(int identicalLengthThreshold) const
{
    vector<Cigar> loci;

    // Each CigarItem generates a new locus
    // or gets added to the most recently added locus.
    for(const CigarItem& cigarItem: cigarItems) {

        // If this is the first CigarItem, create a new locus.
        if(loci.empty()) {
            loci.resize(loci.size() + 1);
            loci.back().cigarItems.push_back(cigarItem);
            continue;
        }

        // If this is a long =, create a new locus.
        if(cigarItem.isLongIdentical(identicalLengthThreshold)) {
            loci.resize(loci.size() + 1);
            loci.back().cigarItems.push_back(cigarItem);
            continue;
        }

        // This is not a long =.
        // If the last locus was a long =, create a new locus.
        if(not loci.empty() and loci.back().cigarItems.back().isLongIdentical(identicalLengthThreshold)) {
            loci.resize(loci.size() + 1);
            loci.back().cigarItems.push_back(cigarItem);
            continue;
        }

        // In all other cases, just add it to the last locus.
        loci.back().cigarItems.push_back(cigarItem);

    }

    return loci;
}



// Return true if this is along identical ('=') CIGAR item.
bool CigarItem::isLongIdentical(int identicalLengthThreshold) const
{
    return c == '=' and n >= identicalLengthThreshold;
}



int Cigar::assembledLength() const
{
    int length = 0;
    for(const CigarItem& cigarItem: cigarItems) {
        switch(cigarItem.c) {
        case '=':
        case 'X':
        case 'I':
            length += cigarItem.n;
            break;
        default:
            break;
        }
    }
    return length;
}



int Cigar::referenceLength() const
{
    int length = 0;
    for(const CigarItem& cigarItem: cigarItems) {
        switch(cigarItem.c) {
        case '=':
        case 'X':
        case 'D':
            length += cigarItem.n;
            break;
        default:
            break;
        }
    }
    return length;
}



int Cigar::matchCount() const
{
    int count = 0;
    for(const CigarItem& cigarItem: cigarItems) {
        if(cigarItem.c == '=') {
            count += cigarItem.n;
        }
    }
    return count;
}



int Cigar::mismatchCount() const
{
    int count = 0;
    for(const CigarItem& cigarItem: cigarItems) {
        if(cigarItem.c == 'X') {
            count += cigarItem.n;
        }
    }
    return count;
}



int Cigar::insertionCount() const
{
    int count = 0;
    for(const CigarItem& cigarItem: cigarItems) {
        if(cigarItem.c == 'I') {
            count += cigarItem.n;
        }
    }
    return count;
}



int Cigar::deletionCount() const
{
    int count = 0;
    for(const CigarItem& cigarItem: cigarItems) {
        if(cigarItem.c == 'D') {
            count += cigarItem.n;
        }
    }
    return count;
}

