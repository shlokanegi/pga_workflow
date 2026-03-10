#pragma once

#include <iosfwd>
#include <string>
using std::ostream;
using std::string;

class PafFile;
class Sequences;

class AlignmentWriter {
public:

    AlignmentWriter(
        const PafFile&,
        const Sequences& reference,
        const Sequences& assembly,
        int identicalLengthThreshold,
        int flankingBaseCount,
        const string& outputName);

private:
    static void writeStyle(ostream& html);
    static void writeMakeAllTablesCopyable(ostream& html);
};
