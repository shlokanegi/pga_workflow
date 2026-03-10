#include "PafFile.hpp"
#include "Alignment.hpp"

#include <fstream>
#include <iostream>
#include <stdexcept>
using namespace std;



PafFile::PafFile(
    const string& pafFileName,
    int minAlignmentQuality,
    int minAlignmentLength)
{

    // Open the file.
    ifstream file(pafFileName);
    if(!file) {
        throw runtime_error("Error opening " + pafFileName);
    }

    // Process one line at a time.
    int lineNumber = 0;
    int alignmentCount = 0;
    string line;
    vector<string> tokens;
    while(true) {

        // Get a line.
        getline(file, line);
        if(!file) {
            break;
        }

        Alignment alignment(line, lineNumber++);


        // If the alignment quality is too low, discard.
        if(alignment.quality < minAlignmentQuality) {
            continue;
        }

        // If the alignment is too short, discard.
        if(alignment.referenceLength() < minAlignmentLength) {
            continue;
        }

        alignments.push_back(alignment);
    }

    // cout << "Kept " << alignments.size() << " alignments from " <<
    //     lineCount << " lines in the input PAF file " << pafFileName << endl;
}
