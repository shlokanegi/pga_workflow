#include "Alignment.hpp"
#include "AlignmentWriter.hpp"
#include "PafFile.hpp"
#include "Sequence.hpp"

#include "CLI/CLI.hpp"

#include <string>
using namespace std;



int main(int argumentCount, char** arguments)
{
    CLI::App app{"Display alignments in a PAF file output by minimap2 with --eqx option."};

	try {
    
        // Get the command line arguments.
	    app.option_defaults()->always_capture_default();

        string referenceFileName;
        app.add_option(
            "-r,--reference",
            referenceFileName,
            "The input FASTA file contaibing the reference.")->required();

        string assemblyFileName;
        app.add_option(
            "-a,--assembly",
            assemblyFileName,
            "The input FASTA file contaibing the assembly.")->required();

        string pafFileName;
        app.add_option(
            "-p,--paf", 
            pafFileName, 
            "The input PAF file.")->required();

        string outputName;
        app.add_option(
            "-o,--output",
            outputName,
            "The base name of output files.")->required();

        int minAlignmentQuality = 60;
        app.add_option(
            "-q,--minAlignmentQuality", 
            minAlignmentQuality, 
            "The minimum alignment quality for an alignment to be considered.");

        int minAlignmentLength = 10000;
        app.add_option(
            "-l,--minAlignmentLength", 
            minAlignmentLength, 
            "The minimum alignment length for an alignment to be considered.");

        int identicalLengthThreshold = 100;
        app.add_option(
            "--identicalLengthThreshold",
            identicalLengthThreshold,
            "Identical length threshold for splitting alignments into loci.");

        int flankingBaseCount = 30;
        app.add_option(
            "--flankingBaseCount",
            flankingBaseCount,
            "Number of flanking bases displayed with each locus.");

        app.parse(argumentCount, arguments);
        
        if(2 * flankingBaseCount > identicalLengthThreshold) {
            throw runtime_error("--flankingBaseCount must be less than half --identicalLengthThreshold.");
        }

        // Read the input files.
        Sequences reference(referenceFileName);
        Sequences assembly(assemblyFileName);
        PafFile pafFile(pafFileName, minAlignmentQuality, minAlignmentLength);
        
        // Create output.
        AlignmentWriter writer(
            pafFile, assembly, reference,
            identicalLengthThreshold,
            flankingBaseCount,
            outputName);

    // Error handling.
	} catch (const CLI::ParseError& error) {
		return app.exit(error);
	} catch (const exception& error) {
		cout << error.what() << endl;
        return 1;
	}
	
	return 0;
}

