#include "Sequence.hpp"

#include <cctype>
#include <fstream>
#include <iostream>
using namespace std;



Sequences::Sequences(const string& fastaFileName)
{
    ifstream fasta(fastaFileName);
    if(!fasta) {
        throw runtime_error("Error opening " + fastaFileName);
    }

    string line;
    while(fasta) {

        // When getting here, we are expecting a new sequence
        // or end of file.
        const char c = fasta.get();
        if(not fasta) {
            break;
        }
        if(c != '>') {
            throw runtime_error("Invalid format, expected '>' on " + fastaFileName);
        }

        Sequence sequence;
        fasta >> sequence.name;

        // Ignore the rest of the line.
        getline(fasta, line);

        // Read the sequence, one line at a time.
        while(fasta and fasta.peek() != '>') {
            getline(fasta, line);
            if(not fasta) {
                break;
            }
            for(const char c: line) {
                if(c == ' ') {
                    continue;
                }
                if(not isValidBaseCharacter(c)) {
                    throw runtime_error("Invalid base character " + to_string(int(c)) + " (" + string(c, 1) + ") in " + fastaFileName);
                }
                sequence.sequence.push_back(c);
            }
        }

        // Store this sequence.
        // cout << sequence.name << " is " << sequence.sequence.size() << " bases." << endl;
        sequenceMap.insert({sequence.name, sequences.size()});
        sequences.push_back(sequence);
    }
    // cout << "Read " << sequences.size() << " sequences from " << fastaFileName << endl;
}



bool Sequences::isValidBaseCharacter(char c)
{
    c = toupper(c);
    return
        c == 'A' or
        c == 'C' or
        c == 'G' or
        c == 'T' or
        c == 'N';
}



// Get the sequence with a given name.
const Sequence& Sequences::getSequence(const string& name) const
{
    auto it = sequenceMap.find(name);
    if(it == sequenceMap.end()) {
        throw runtime_error(name + " not found.");
    }
    const uint64_t sequenceIndex = it->second;
    return sequences[sequenceIndex];
}
