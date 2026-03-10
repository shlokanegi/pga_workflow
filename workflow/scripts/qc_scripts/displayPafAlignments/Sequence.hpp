#pragma once

#include <map>
#include <string>
#include <vector>
using std::map;
using std::string;
using std::vector;



// Class used to describe a sequence in a FASTA file.
class Sequence {
public:
    string name;
    vector<char> sequence;
    uint64_t length() const
    {
        return sequence.size();
    }
};



// Class used to describe all the sequences in a FASTA file.
class Sequences {
public:
    vector<Sequence> sequences;

    // Map sequence names to indexes in the sequences vector.
    map<string, int> sequenceMap;

    Sequences(const string& fastaFileName);

    // Get the sequence with a given name.
    const Sequence& getSequence(const string&) const;

private:
    static bool isValidBaseCharacter(char c);
};
