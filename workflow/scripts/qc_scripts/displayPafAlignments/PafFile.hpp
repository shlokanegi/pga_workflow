#pragma once

#include <string>
#include <vector>
using std::string;
using std::vector;

class Alignment;

class PafFile {
public:
    vector<Alignment> alignments;

    PafFile(
        const string& pafFileName,
        int minAlignmentQuality,
        int minAlignmentLength);
};
