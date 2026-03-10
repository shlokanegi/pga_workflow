#include "CLI11.hpp"

#include <boost/algorithm/string.hpp>

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <utility>
using namespace std;

const string version = "4";


// Compute a Q value given a rate.
// This returns a Nan if the rate is 0.
double Q(double rate) 
{
    return -10. * log10(rate);
}

// Calculate median of a vector of doubles.
double median(vector<double>& values)
{
    if(values.empty()) {
        return 0.0;
    }
    sort(values.begin(), values.end());
    const size_t n = values.size();
    if(n % 2 == 0) {
        return (values[n/2 - 1] + values[n/2]) / 2.0;
    } else {
        return values[n/2];
    }
}


// Reference segments and assembled segments.
class Segment {
public:
    string name;
    int length;
    Segment() : length(0) {}
    Segment(const string& name, int length) :
        name(name), length(length) {}
};
map<string, Segment> referenceSegments;
map<string, Segment> assembledSegments;



class SegmentPortion {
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
};



// Alignments, stored keyed by the reference segment name.
class Alignment {
public:
    SegmentPortion referenceSegmentPortion;
    SegmentPortion assembledSegmentPortion;
    string strand;
    int matchingBaseCount;
    int alignmentLength;
    int mappingQuality;
    vector< pair<int, char> > cigarData;
    
    // Order by begin in reference.
    bool operator<(const Alignment& that) const
    {
        return 
            referenceSegmentPortion.begin < 
            that.referenceSegmentPortion.begin;
    }
};
map<string, vector<Alignment> > alignments;



void read(
    const string& inputFileName,
    int minAlignmentQuality,
    int minAlignmentLength);
    
void analyze(
    int minAlignmentQuality,
    int minAlignmentLength,
    int pixelsPerMb,
    double redQ,
    double greenQ,
    const string& outputFileBaseName
    );
void writeStyle(ostream&);
void writeAlignmentsTable(
    const Segment& referenceSegment,
    const vector<Alignment>& referenceSegmentAlignments,
    ostream& html,
    ostream& csv,
    uint64_t& totalMatchingBaseCount,
    uint64_t& totalAlignmentLength,
    uint64_t& totalMismatchCount,
    uint64_t& totalInsertCount,
    uint64_t& totalDeleteCount,
    uint64_t& totalReferenceLength,
    uint64_t& totalAlignedBases,
    vector<double>& identityValues,
    vector<double>& mismatchRateValues,
    vector<double>& insertRateValues,
    vector<double>& deleteRateValues
    );
void writeAlignmentsSvg(
    const Segment& referenceSegment,
    const vector<Alignment>& referenceSegmentAlignments,
    int pixelsPerMb,
    double redQ,
    double greenQ,
    ostream& html);
string getCigarString(const vector<string>& tokens);
vector< pair<int, char> > parseCigarString(const string&);


// Count the total number of mismatches, insertions, deletions
// on a CIGAR string.
class CigarInfo {
public:
    int mismatchCount;
    int insertCount;
    int deleteCount;
    double mismatchRate(int referenceLength) const {
        return double(mismatchCount) / double(referenceLength);
    }
    double insertRate(int referenceLength) const {
        return double(insertCount) / double(referenceLength);
    }
    double deleteRate(int referenceLength) const {
        return double(deleteCount) / double(referenceLength);
    }
};
CigarInfo countCigar(const vector< pair<int, char> >);


int main(int argumentCount, char** arguments)
{
    CLI::App app{"Analyze alignments in a PAF file output by minimap2."};

	try {
    
        // Get the command line arguments.

        string inputFileName;
        app.add_option(
            "-i,--input", 
            inputFileName, 
            "The input PAF file.")->required();

        string outputFileName;
        app.add_option(
            "-o,--output", 
            outputFileName, 
            "The output html file.")->required();

        int minAlignmentQuality = 60;
        app.add_option(
            "-q,--minAlignmentQuality", 
            minAlignmentQuality, 
            "The minimum alignment quality for an alignment to be considered.", 
            true);

        int minAlignmentLength = 10000;
        app.add_option(
            "-l,--minAlignmentLength", 
            minAlignmentLength, 
            "The minimum alignment length for an alignment to be considered.", 
            true);

        int pixelsPerMb = 5;
        app.add_option(
            "-p,--pixelsPerMb", 
            pixelsPerMb, 
            "The number of pixels per Mb for display.",
            true);
            
        double redQ = 20.;
        app.add_option(
            "--redQ", 
            redQ, 
            "Color red alignments with mismatch Q up to this value.",
            true);
            
        double greenQ = 50.;
        app.add_option(
            "--greenQ", 
            greenQ, 
            "Color green alignments with mismatch Q up to this value.",
            true);

        app.parse(argumentCount, arguments);
        
        // Read the input PAF file.
        read(inputFileName, minAlignmentQuality, minAlignmentLength);
        
        // Analyze the alignments.
        analyze(minAlignmentQuality, minAlignmentLength, 
            pixelsPerMb, redQ, greenQ, outputFileName);

	} catch (const CLI::ParseError& error) {
		return app.exit(error);
	} catch (const exception& error) {
		cout << error.what() << endl;
        return 1;
	}
	
	return 0;
}



// Read the input PAF file.
void read(
    const string& inputFileName,
    int minAlignmentQuality,
    int minAlignmentLength)
{
    // Open the file.
	ifstream file(inputFileName);
    if(!file) {
        throw runtime_error("Error opening " + inputFileName);
    }
    
    // Process one line at a time.
	int lineCount = 0;
    int alignmentCount = 0;
	string line;
    vector<string> tokens;
	while(true) {
        
        // Get a line.
		getline(file, line);
		if(!file) {
			break;
		}
		++lineCount;
        
        // Parse it.
        boost::algorithm::split(tokens, line, boost::algorithm::is_any_of("\t"));
        if(tokens.size() < 12) {
            throw runtime_error("Invalid line in input PAF file. expected at least 12 "
                "tab separated tokens.");
        }
        
        // If the alignment quality is too low, discard.
        const int alignmentQuality = atoi(tokens[11].c_str());
        if(alignmentQuality < minAlignmentQuality) {
            continue;
        }
        
        // If the alignment is too short, discard.
        const int referenceSegmentBegin = atoi(tokens[7].c_str());
        const int referenceSegmentEnd = atoi(tokens[8].c_str());
        if(referenceSegmentEnd - referenceSegmentBegin < minAlignmentLength) {
            continue;
        }
        
        ++alignmentCount;

        // Extract alignment information.
        const string& assembledSegmentName = tokens[0];
        const int assembledSegmentLength = atoi(tokens[1].c_str());
        const int assembledSegmentBegin = atoi(tokens[2].c_str());
        const int assembledSegmentEnd = atoi(tokens[3].c_str());
        const string& strand = tokens[4];
        const string& referenceSegmentName = tokens[5];
        const int referenceSegmentLength = atoi(tokens[6].c_str());
        const int matchingBaseCount = atoi(tokens[9].c_str());
        const int alignmentLength = atoi(tokens[10].c_str());
        const int mappingQuality = atoi(tokens[11].c_str());
        const string cigarString = getCigarString(tokens);
        const vector< pair<int, char> > cigarData = parseCigarString(cigarString);
                
        // Update the assembled segments.
        {
            const auto it = assembledSegments.find(assembledSegmentName);
            if(it == assembledSegments.end()) {
                assembledSegments.insert(make_pair(assembledSegmentName, 
                Segment(assembledSegmentName, assembledSegmentLength)));
            } else {
                if(it->second.length != assembledSegmentLength) {
                    throw runtime_error("Inconsistent length in PAF file "
                        "for assembled segment " + assembledSegmentName);
                }
            }
        }
        
        // Update the reference segments.
        {
            const auto it = referenceSegments.find(referenceSegmentName);
            if(it == referenceSegments.end()) {
                referenceSegments.insert(make_pair(referenceSegmentName, 
                Segment(referenceSegmentName, referenceSegmentLength)));
            } else {
                if(it->second.length != referenceSegmentLength) {
                    throw runtime_error("Inconsistent length in PAF file "
                        "for reference segment " + referenceSegmentName);
                }
            }
        }
        
        // Store the alignment.
        Alignment alignment;
        alignment.referenceSegmentPortion.name = referenceSegmentName;
        alignment.referenceSegmentPortion.begin = referenceSegmentBegin;
        alignment.referenceSegmentPortion.end = referenceSegmentEnd;
        alignment.assembledSegmentPortion.name = assembledSegmentName;
        alignment.assembledSegmentPortion.begin = assembledSegmentBegin;
        alignment.assembledSegmentPortion.end = assembledSegmentEnd;
        alignment.strand = strand;
        alignment.matchingBaseCount = matchingBaseCount;
        alignment.alignmentLength = alignmentLength;
        alignment.mappingQuality = mappingQuality;
        alignment.cigarData = cigarData;
        alignments[referenceSegmentName].push_back(alignment);
	}
    
    cout << "Found " << alignmentCount << 
        " alignments involving " << 
        referenceSegments.size() << 
        " reference segments and " << assembledSegments.size() << 
        " assembled segments." << endl;
}



// Analyze the alignments.
void analyze(
    int minAlignmentQuality,
    int minAlignmentLength,
    int pixelsPerMb,
    double redQ,
    double greenQ,
    const string& outputFileBaseName)
{
    ofstream html(outputFileBaseName + ".html");
    html <<
        "<!DOCTYPE html>"
        "<html>"
        "<head>"
        "<meta charset='UTF-8'>"
        "<title>Alignments</title>";
    writeStyle(html);

    ofstream csv(outputFileBaseName + ".csv");
    csv <<
        "Reference name,"
        "Reference length,"
        "Reference begin,"
        "Reference end,"
        "Reference aligned length,"
        "Strand,"
        "Assembled name,"
        "Assembled length,"
        "Assembled begin,"
        "Assembled end,"
        "Assembled aligned length,"
        "Matching base count,"
        "Alignment length,"
        "Mapping quality,"
        "Mismatch count,"
        "Insert count,"
        "Delete count,"
        "Mismatch rate,"
        "Insert rate,"
        "Delete rate,"
        "Identity,"
        "Mismatch Q,"
        "Insert Q,"
        "Delete Q,"
        "Identity Q,"
        "\n";

    
    html << "</head><body>" 
        "<h1>Alignments</h1>"
        "<p>Written by analyzePaf version " << version << "."
        "<p>This summary includes alignments with quality at least " <<
        minAlignmentQuality << " that are at least " <<
        minAlignmentLength << " bases long." << 
        "<p>Scale is " << pixelsPerMb << " pixels per Mb: " <<
        "<svg width='100' height='10' style='background-color:grey'></svg>" <<
        "<p>Alignment sketches are colored by mismatch rate: "
        "Q&leq;" << redQ << " red, Q=" << 
        (redQ+greenQ)/2. << " yellow, Q&geq;" << 
        greenQ << " green." << endl;


        
    // Write a color legend for Q.
    html << "<table><tr>";
    html << "<td>&leq;" << redQ;
    const int qIntervalCount = 10;
    for(int i=1; i<qIntervalCount; i++) {
        const double Q = redQ + double(i) * (greenQ - redQ) / double(qIntervalCount); 
        html << "<td>" << Q;
    }
    html << "<td>&geq;" << greenQ;
    html << "<tr><td style='background-color:red'>&nbsp;";
    for(int i=1; i<qIntervalCount; i++) {
        const double Q = redQ + double(i) * (greenQ - redQ) / double(qIntervalCount); 
        double hue = 120. * (Q - redQ) / (greenQ - redQ);        
        html << "<td style='background-color:hsl(" << int(hue) << ",80%,50%)'>";
    }
    html << "<td style='background-color:green'>";
    html << "</table>";


    
    // Sort the reference segments by decreasing length.
    vector< pair<int, string> > referenceSegmentsTable;
    for(const auto& p: referenceSegments) {
        const Segment& referenceSegment = p.second;
        referenceSegmentsTable.push_back(
            make_pair(referenceSegment.length, referenceSegment.name));
    }
    sort(referenceSegmentsTable.begin(), referenceSegmentsTable.end(),
        greater< pair<int, string> >());
        
        
        
    // Loop over reference segments, in order of decreasing length.
    uint64_t totalMatchingBaseCount = 0;
    uint64_t totalAlignmentLength = 0;
    uint64_t totalMismatchCount = 0;
    uint64_t totalInsertCount = 0;
    uint64_t totalDeleteCount = 0;
    uint64_t totalReferenceLength = 0;
    uint64_t totalAlignedBases = 0;
    
    // Vectors to collect individual values for median calculation
    vector<double> identityValues;
    vector<double> mismatchRateValues;
    vector<double> insertRateValues;
    vector<double> deleteRateValues;
    
    for(const auto& p: referenceSegmentsTable) {
        const string& referenceSegmentName = p.second;
        const Segment& referenceSegment = referenceSegments[referenceSegmentName];
        vector<Alignment>& referenceSegmentAlignments = alignments[referenceSegmentName];
        
        // Sort the alignments for this reference segment
        // in order of begin position in the reference.
        sort(referenceSegmentAlignments.begin(), referenceSegmentAlignments.end());
        
        html << "<h2>Alignments to " << referenceSegment.name << 
            "</h2><p>This reference segment is "<< referenceSegment.length << 
            " bases long and has " << 
        referenceSegmentAlignments.size() << " alignments.";
        
        writeAlignmentsSvg(
            referenceSegment, 
            referenceSegmentAlignments, 
            pixelsPerMb,
            redQ, greenQ, 
            html);    
        writeAlignmentsTable(
            referenceSegment, 
            referenceSegmentAlignments, 
            html,
            csv,
            totalMatchingBaseCount,
            totalAlignmentLength,
            totalMismatchCount,
            totalInsertCount,
            totalDeleteCount,
            totalReferenceLength,
            totalAlignedBases,
            identityValues,
            mismatchRateValues,
            insertRateValues,
            deleteRateValues
            );    
    }

    // Calculate averages (weighted by alignment lengths)
    const double averageIdentity = double(totalMatchingBaseCount)/double(totalAlignmentLength);
    const double averageMismatchRate = double(totalMismatchCount)/double(totalReferenceLength);
    const double averageInsertRate = double(totalInsertCount)/double(totalReferenceLength);
    const double averageDeleteRate = double(totalDeleteCount)/double(totalReferenceLength);
    const double globalErrorRate = totalAlignedBases > 0
        ? double(totalMismatchCount + totalInsertCount + totalDeleteCount) / double(totalAlignedBases)
        : 0.0;
    
    // Calculate Q values for averages
    const double perfectRate = 1.e-7;
    const double averageIdentityQ = Q(max(1. - averageIdentity, perfectRate));
    const double averageMismatchQ = Q(max(averageMismatchRate, perfectRate));
    const double averageInsertQ = Q(max(averageInsertRate, perfectRate));
    const double averageDeleteQ = Q(max(averageDeleteRate, perfectRate));
    
    // Write stats to TSV file
    ofstream statsTsv(outputFileBaseName + "_stats.tsv");
    statsTsv << "Metric\tStatistic\tValue\tQ_value\n";
    statsTsv << "Identity\tAverage\t" << fixed << setprecision(6) << averageIdentity << "\t" << fixed << setprecision(2) << averageIdentityQ << "\n";
    statsTsv << "Mismatch_rate\tAverage\t" << scientific << setprecision(6) << averageMismatchRate << "\t" << fixed << setprecision(2) << averageMismatchQ << "\n";
    statsTsv << "Insert_rate\tAverage\t" << scientific << setprecision(6) << averageInsertRate << "\t" << fixed << setprecision(2) << averageInsertQ << "\n";
    statsTsv << "Delete_rate\tAverage\t" << scientific << setprecision(6) << averageDeleteRate << "\t" << fixed << setprecision(2) << averageDeleteQ << "\n";
    statsTsv << "Global_error_rate\tAverage\t" << scientific << setprecision(6) << globalErrorRate
             << "\t" << fixed << setprecision(2) << Q(max(globalErrorRate, perfectRate)) << "\n";
    
    html << 
        "<h2>Averages</h2>"
        "<table>"
        "<tr><td>Average identity<td class=centered>" << fixed << setprecision(4) << averageIdentity <<
        "<tr><td>Average mismatch rate<td class=centered>" << scientific << setprecision(2) << averageMismatchRate << 
        "<tr><td>Average insert rate<td class=centered>" << scientific << setprecision(2) << averageInsertRate <<
        "<tr><td>Average delete rate<td class=centered>" << scientific << setprecision(2) << averageDeleteRate <<
        "<tr><td>Average identity Q<td class=centered>" << fixed << setprecision(1) << averageIdentityQ <<
        "<tr><td>Average mismatch rate Q<td class=centered>"<< fixed << setprecision(1) << averageMismatchQ << 
        "<tr><td>Average insert rate Q<td class=centered>"<< fixed << setprecision(1) << averageInsertQ <<
        "<tr><td>Average delete rate Q<td class=centered>"<< fixed << setprecision(1) << averageDeleteQ <<
        "</table>"
        "</body></html>";
        
    cout << "Average identity " << fixed << setprecision(4) << averageIdentity << endl;
    cout << "Average mismatch rate " << scientific << setprecision(2) << averageMismatchRate << endl;
    cout << "Average insert rate " << scientific << setprecision(2) << averageInsertRate << endl;
    cout << "Average delete rate " << scientific << setprecision(2) << averageDeleteRate << endl;
    cout << "Average identity Q " << fixed << setprecision(1) << averageIdentityQ << endl;
    cout << "Average mismatch Q " << fixed << setprecision(1) << averageMismatchQ << endl;
    cout << "Average insert Q " << fixed << setprecision(1) << averageInsertQ << endl;
    cout << "Average delete Q " << fixed << setprecision(1) << averageDeleteQ << endl;
}


void writeStyle(ostream& html)
{
    html << R"%(
<style>
    body {
        font-family: Arial;
    }
    pre {
        font-family: courier;
    }
    p, input {
        font-size: 16px;
    }
    h1, h2, h3 {
        color: DarkSlateBlue;
    }
    table {
        border-collapse: collapse;
    }
    th, td {
        border: 2px solid MediumSlateBlue;
    }
    th {
        font-weight: bold;
        text-align: center;
    }
    th.left {
        text-align: left;
    }
    td.centered {
        text-align: center;
    }
    td.right {
        text-align: right;
    }
    a {
        color: DarkSlateBlue;
    }
    
</style>
    )%";

}



void writeAlignmentsTable(
    const Segment& referenceSegment,
    const vector<Alignment>& referenceSegmentAlignments,
    ostream& html,
    ostream& csv,
    uint64_t& totalMatchingBaseCount,
    uint64_t& totalAlignmentLength,
    uint64_t& totalMismatchCount,
    uint64_t& totalInsertCount,
    uint64_t& totalDeleteCount,
    uint64_t& totalReferenceLength,
    uint64_t& totalAlignedBases,
    vector<double>& identityValues,
    vector<double>& mismatchRateValues,
    vector<double>& insertRateValues,
    vector<double>& deleteRateValues
)
{
            
    // Write a table containing the alignments.
    html << 
        "<h4>Alignments to " << referenceSegment.name << 
        " sorted by begin position in " <<
        referenceSegment.name << 
        "</h4><table>"
        "<tr>"
        "<th colspan=3>Reference segment"
        "<th colspan=6>Assembled segment"
        "<th rowspan=2>Matching<br>base<br>count"
        "<th rowspan=2>Alignment<br>length"
        "<th rowspan=2>Mapping<br>quality"
        "<th colspan=3>Number"
        "<th colspan=4>Rate"
        "<th colspan=4>Q (dB)"        
        "<tr>"
        "<th>Begin"
        "<th>End"
        "<th>Aligned<br>Length"
        "<th>Name"
        "<th>Length"
        "<th>Strand"
        "<th>Begin"
        "<th>End"
        "<th>Aligned<br>length"

        // Counts.
        "<th>Mismatch"
        "<th>Insert"
        "<th>Delete"

        // Rates.
        "<th>Mismatch"
        "<th>Insert"
        "<th>Delete"
        "<th>Identity"

        // Q.
        "<th>Mismatch"
        "<th>Insert"
        "<th>Delete"
        "<th>Identity";
        
    for(const Alignment& alignment: referenceSegmentAlignments) {
        const CigarInfo cigarInfo = countCigar(alignment.cigarData);
        const int referenceLength = 
            alignment.referenceSegmentPortion.end -
            alignment.referenceSegmentPortion.begin;
        const int alignedBases =
            alignment.assembledSegmentPortion.end -
            alignment.assembledSegmentPortion.begin;

        const double mismatchRate = cigarInfo.mismatchRate(referenceLength);
        const double insertRate = cigarInfo.insertRate(referenceLength);
        const double deleteRate = cigarInfo.deleteRate(referenceLength);
        const double identity = double(alignment.matchingBaseCount) / double(alignment.alignmentLength);

        // Collect values for median calculation
        identityValues.push_back(identity);
        mismatchRateValues.push_back(mismatchRate);
        insertRateValues.push_back(insertRate);
        deleteRateValues.push_back(deleteRate);

        // The Q values below can be NaN, in which case
        // they are written to html as inf.
        const double mismatchQ = Q(mismatchRate);
        const double insertQ = Q(insertRate);
        const double deleteQ = Q(deleteRate);

        // For output to csv, we replace inf with a conventional value.
        const double perfectRate = 1.e-7;
        const double mismatchQCsv = Q(max(mismatchRate, perfectRate));
        const double insertQCsv= Q(max(insertRate, perfectRate));
        const double deleteQCsv = Q(max(deleteRate, perfectRate));

        // Html output.
        html << "<tr>"
            "<td class=centered>" << alignment.referenceSegmentPortion.begin << 
            "<td class=centered>" << alignment.referenceSegmentPortion.end << 
            "<td class=centered>" << referenceLength <<  
            "<td class=centered>" << alignment.assembledSegmentPortion.name << 
            "<td class=centered>" << 
                assembledSegments[alignment.assembledSegmentPortion.name].length << 
            "<td class=centered>" << alignment.strand << 
            "<td class=centered>" << alignment.assembledSegmentPortion.begin << 
            "<td class=centered>" << alignment.assembledSegmentPortion.end << 
            "<td class=centered>" << 
                alignment.assembledSegmentPortion.end -
                alignment.assembledSegmentPortion.begin <<  
            "<td class=centered>" << alignment.matchingBaseCount <<
            "<td class=centered>" << alignment.alignmentLength <<
            "<td class=centered>" << alignment.mappingQuality <<

            // Numbers.
            "<td class=centered>" << cigarInfo.mismatchCount <<
            "<td class=centered>" << cigarInfo.insertCount <<
            "<td class=centered>" << cigarInfo.deleteCount <<

            // Rates.
            "<td class=centered>" << scientific << setprecision(2) <<  mismatchRate <<
            "<td class=centered>" << scientific << setprecision(2) <<  insertRate <<
            "<td class=centered>" << scientific << setprecision(2) <<  deleteRate <<
            "<td class=centered>" << fixed << setprecision(4) << identity <<

            // Q
            "<td class=centered>" << fixed << setprecision(1) <<  mismatchQ <<
            "<td class=centered>" << fixed << setprecision(1) <<  insertQ <<
            "<td class=centered>" << fixed << setprecision(1) <<  deleteQ <<
            "<td class=centered>" << fixed << setprecision(1) << Q(1. - identity);


        // Csv output.
        csv <<
            referenceSegment.name << "," <<
            referenceSegment.length << "," <<
            alignment.referenceSegmentPortion.begin << "," <<
            alignment.referenceSegmentPortion.end << "," <<
            referenceLength <<  "," <<
            alignment.strand <<  "," <<
            alignment.assembledSegmentPortion.name <<  "," <<
            assembledSegments[alignment.assembledSegmentPortion.name].length <<  "," <<
            alignment.assembledSegmentPortion.begin <<  "," <<
            alignment.assembledSegmentPortion.end <<  "," <<
            alignment.assembledSegmentPortion.end - alignment.assembledSegmentPortion.begin <<  "," <<
            alignment.matchingBaseCount <<  "," <<
            alignment.alignmentLength <<  "," <<
            alignment.mappingQuality <<  "," <<

            // Numbers.
            cigarInfo.mismatchCount <<  "," <<
            cigarInfo.insertCount <<  "," <<
            cigarInfo.deleteCount <<  "," <<

            // Rates.
            scientific << setprecision(2) <<  mismatchRate <<  "," <<
            scientific << setprecision(2) <<  insertRate <<  "," <<
            scientific << setprecision(2) <<  deleteRate <<  "," <<
            fixed << setprecision(4) << identity <<  "," <<

            // Q
            fixed << setprecision(1) <<  mismatchQCsv <<  "," <<
            fixed << setprecision(1) <<  insertQCsv <<  "," <<
            fixed << setprecision(1) <<  deleteQCsv <<  "," <<
            fixed << setprecision(1) <<
                Q(max(1. - identity, perfectRate)) << "," <<
                "\n";



            // Accumulate totals.
            totalMatchingBaseCount += alignment.matchingBaseCount;
            totalAlignmentLength += alignment.alignmentLength;
            totalMismatchCount += cigarInfo.mismatchCount;
            totalInsertCount += cigarInfo.insertCount;
            totalDeleteCount += cigarInfo.deleteCount;
            totalReferenceLength += referenceLength;
            totalAlignedBases += alignedBases;
    }
    html << "</table>";
}


void writeAlignmentsSvg(
    const Segment& referenceSegment,
    const vector<Alignment>& referenceSegmentAlignments,
    int pixelsPerMb, 
    double greenQ, double redQ,
    ostream& html)
{
    // Horizontal sizing.
    const int width = 
        pixelsPerMb * (referenceSegment.length / 1000000.) + 0.5;
    
    // Vertical sizing.
    const int pixelHeight = 8;
    const int verticalSpacing = 2;

    html << "<h4>Alignments to " << referenceSegment.name << 
        " sorted by assembled segment, "
        "and for each assembled segment by begin position in " << 
        referenceSegment.name <<
        "</h4>";
        
    // Begin the table and write the reference segment.
    html << "<table><tr><td>" << referenceSegment.name << 
        "<td><svg width=" << width << " height=" << pixelHeight << ">\n" <<
        "<rect x='0' y='0' height='" << pixelHeight <<
        "' width='" << width << 
        "' style='fill:pink; stroke:none;'/>\n"
        "</svg>"; 

    // Gather the alignments by assembled segment.
    map<string, vector<Alignment> > alignmentsByAssembledSegment;
    for(const Alignment& alignment: referenceSegmentAlignments) {
        const string& assembledSegmentName =
            alignment.assembledSegmentPortion.name;
        alignmentsByAssembledSegment[assembledSegmentName].push_back(alignment);
    }
    
    // For each assembled segment, compute a weighted average of
    // the alignment ranges.
    vector< pair<double, string> > assembledSegments;
    for(const auto& p: alignmentsByAssembledSegment) {
        const string& assembledSegmentName = p.first;
        const vector<Alignment>& alignments = p.second;
        double sum0 = 0;
        double sum1 = 0;
        for(const Alignment& alignment: alignments) {
            const double weight = alignment.referenceSegmentPortion.length();
            const double center = alignment.referenceSegmentPortion.center();
            sum0 += weight;
            sum1 += weight * center;   
        }
        assembledSegments.push_back(make_pair(sum1/sum0, assembledSegmentName));        
    }
    sort(assembledSegments.begin(), assembledSegments.end());
    
    
    // Loop over assembled segments in this order.
    for(const auto& p: assembledSegments) {
        const string& assembledSegmentName = p.second;
        const vector<Alignment>& alignments = 
            alignmentsByAssembledSegment[assembledSegmentName];
        html << "<tr>";
        html << "<td>" << assembledSegmentName;
        html << "<td>";
        const int height = 
            pixelHeight * alignments.size() +
            verticalSpacing * (alignments.size()-1);
        html << 
            "<svg width=" << width << " height=" << height << ">\n";
            
        // Loop over alignments for this assembled segment.
        for(int i=0; i<alignments.size(); i++) {
            const Alignment& alignment = alignments[i];
            const double x = pixelsPerMb * 
                (alignment.referenceSegmentPortion.begin / 1000000.);
            const double width = pixelsPerMb * 
                (alignment.referenceSegmentPortion.length() / 1000000.);
            const int y = i * (pixelHeight + verticalSpacing);
            const double mismatchRate =     
                countCigar(alignment.cigarData).mismatchRate(alignment.referenceSegmentPortion.length());
            const double mismatchQ = Q(mismatchRate);
            double hue = 120. * (1. - (mismatchQ - redQ) / (greenQ - redQ));    
            hue = max(hue, 0.);
            hue = min(hue, 120.);
            html << 
                "<rect x='" << x << "' y='" << y << 
                "' height='" << pixelHeight <<
                "' width='" << width << 
                "' style='fill:hsl(" << int(hue) << ",80%,50%); stroke:none;'>"
                "<title>Mismatch Q " << fixed << setprecision(1) << mismatchQ << " dB</title>"
                "</rect>\n";
        }
                
        html << "</svg>";
    }
    
    // End the table.
    html << "</table>";
            
    
#if 0    
    // Horizontal sizing.
    const int width = 
        pixelsPerMb * (referenceSegment.length / 1000000.) + 0.5;
    
    // Vertical sizing.
    const int pixelHeight = 8;
    const int verticalSpacing = 2;
    const int height = 
        pixelHeight +
        referenceSegmentAlignments.size() * (pixelHeight + verticalSpacing);
        
    // Begin the svg.    
    html << "<h4>Alignments to " << referenceSegment.name << 
        " sorted by assembled segment, "
        "and for each assembled segment by begin position in " << 
        referenceSegment.name <<
        "</h4><p><svg width=" << width << " height=" << height << ">\n";
    
    // Reference segment.
    html << 
        "<rect x='0' y='0' height='" << pixelHeight <<
        "' width='" << width << 
        "' style='fill:pink; stroke:none;'/>\n";

    for(int i=0; i<referenceSegmentAlignments.size(); i++) {
        const Alignment& alignment = referenceSegmentAlignments[i];
        const double x = pixelsPerMb * 
            (alignment.referenceSegmentPortion.begin / 1000000.);
        const double width = pixelsPerMb * 
            (alignment.referenceSegmentPortion.length() / 1000000.);
        const int y = (i+1) * (pixelHeight + verticalSpacing);
        html << 
            "<rect x='" << x << "' y='" << y << 
            "' height='" << pixelHeight <<
            "' width='" << width << 
            "' style='fill:green; stroke:none;'/>\n";
    }
    
    // End the svg.    
    html << "</svg>";
#endif
}




// Given the tokens in a line, find the cigar string.
// It is an unknown column after the first 12 columns,
// and begins with "cg:Z:"
string getCigarString(const vector<string>& tokens)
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


// Return a vector of pairs (int, char) representing a CIGAR string.
vector< pair<int, char> > parseCigarString(const string& s)
{
    vector< pair<int, char> > v;
    string::size_type i = 0;
    while(i < s.size()) {
    
        int n = 0;
        for(; i < s.size(); ++i) {
            const char c = s[i];
            if(std::isdigit(c)) {
                n *= 10;
                n += (c - '0');
            } else {
                v.push_back(make_pair(n, c));
                break;
            }
        } 
        i++;        
    }
    return v;
}



CigarInfo countCigar(const vector< pair<int, char> > v)
{
    CigarInfo info;
    info.mismatchCount = 0;
    info.insertCount = 0;
    info.deleteCount = 0;
    for(const auto& p: v) {
        const int n = p.first;
        const char c = p.second;
        switch(c) {
        case 'X': 
            info.mismatchCount += n;
            break;
        case 'I': 
            info.insertCount += n;
            break;
        case 'D': 
            info.deleteCount += n;
            break;
        case '=': 
            break;
        default:
            throw runtime_error(string("Unexpected character ") + c +
                " in CIGAR string.");
        }
    }
    
    return info;
}

        
    
    


