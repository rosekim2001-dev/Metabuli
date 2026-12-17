#include "LocalParameters.h"
#include "Parameters.h"
#include "FileUtil.h"
#include "common.h"
#include "CandidateDBReader.h"
#include "Reporter.h"
#include "TaxonomyWrapper.h"
#include "DBReader.h"
#include "GroupGenerator.h"
#include "Util.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef OPENMP
#include <omp.h>
#endif

namespace {

constexpr size_t MAX_REPORT_ROWS = 50;
constexpr size_t OUTPUT_CHUNK = 65536;


constexpr double ABUNDANCE_EXPONENT = 1.0;
// Floor on the iteration count so a single lucky step cannot report
// convergence before the abundances have moved at all.
constexpr int EM_MIN_ITER = 3;

constexpr double SQUAREM_STEP_MIN = -20.0;
constexpr double SQUAREM_STEP_MAX = 1.0;
// An aggressive step is only kept if it does not lower the likelihood; otherwise
// it is halved back towards -1 this many times before giving up on it.
constexpr int SQUAREM_MAX_BACKTRACK = 4;

void normalize(std::vector<double> &x) {
    double sum = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        sum += x[i];
    }
    if (sum > 0.0) {
        for (size_t i = 0; i < x.size(); ++i) {
            x[i] /= sum;
        }
    }
}

void addScoreToClade(
    TaxonomyWrapper *taxonomy,
    TaxID taxId,
    double score,
    std::unordered_map<TaxID, double> &cladeScoreSums)
{
    if (taxId == 0 || !taxonomy->nodeExists(taxId)) {
        return;
    }
    const TaxonNode *taxon = taxonomy->taxonNode(taxId);
    cladeScoreSums[taxon->taxId] += score;
    while (taxon->parentTaxId != taxon->taxId && taxonomy->nodeExists(taxon->parentTaxId)) {
        taxon = taxonomy->taxonNode(taxon->parentTaxId);
        cladeScoreSums[taxon->taxId] += score;
    }
}

void addAverageScoresToMap(
    const std::unordered_map<TaxID, double> &cladeScoreSums,
    const std::unordered_map<TaxID, TaxonCounts> &cladeCounts,
    std::unordered_map<TaxID, double> &avgScores)
{
    avgScores.reserve(avgScores.size() + cladeScoreSums.size());
    for (const auto &taxScore : cladeScoreSums) {
        auto countIt = cladeCounts.find(taxScore.first);
        if (countIt == cladeCounts.end() || countIt->second.cladeCount == 0) {
            continue;
        }
        avgScores[taxScore.first] = taxScore.second / static_cast<double>(countIt->second.cladeCount);
    }
}

// ---------------------------------------------------------------------------
// Candidate DB -> EM observations
// ---------------------------------------------------------------------------

// One (query, candidate species) pair: the unit the E-step assigns responsibility to.
// A query is one read, or, with --read-groupings 1, one read group.
struct Observation {
    uint32_t spIdx;   // index into CandidateSet::speciesList
    float weight;     // ScoreModel::weight of the query's score for the species
};

// Turns a candidate's score into the score part of its likelihood weight.
//   --em-score-mode 0: idScore^p.
//   --em-score-mode 1: exp(lambda * (S - S_best)), with S = idScore * read length.
struct ScoreModel {
    int mode;
    double lambda;
    double power;

    explicit ScoreModel(const LocalParameters &par)
        : mode(par.emScoreMode), lambda(par.emLambda), power(par.scorePower) {}

    // The per-read score the weight is computed from: idScore, or S in mode 1.
    double score(float idScore, uint32_t queryLength) const {
        return mode == 0 ? static_cast<double>(idScore)
                         : static_cast<double>(idScore) * static_cast<double>(queryLength);
    }

    // bestScore is the highest score() among the query's candidates.
    double weight(double score, double bestScore) const {
        return mode == 0 ? std::pow(score, power) : std::exp(lambda * (score - bestScore));
    }
};

struct CandidateSet {
    // Observations grouped by EM query: query q owns [queryOffsets[q], queryOffsets[q+1]).
    // Without read grouping, query q is candidate DB entry q.
    std::vector<Observation> obs;
    std::vector<uint32_t> queryOffsets;
    std::vector<TaxID> speciesList;                 // compact index -> species taxId
    std::unordered_map<TaxID, uint32_t> sp2idx;
    // How many reads each query stands for in the M-step. Empty means 1 for every
    // query: the per-read EM, or --group-weight 0.
    std::vector<uint32_t> queryMass;
    size_t readsWithCandidates = 0;    // candidate DB entries with >= 1 candidate
    size_t queriesWithCandidates = 0;  // EM queries with >= 1 observation
    double totalMass = 0.0;            // R: summed mass of the queries with observations

    size_t queryCount() const {
        return queryOffsets.empty() ? 0 : queryOffsets.size() - 1;
    }

    double massOf(size_t q) const {
        return queryMass.empty() ? 1.0 : static_cast<double>(queryMass[q]);
    }
};

bool loadObservations(
    CandidateDBReader &reader,
    size_t entryCount,
    const LocalParameters &par,
    CandidateSet &cs)
{
    const ScoreModel model(par);
    cs.queryOffsets.reserve(entryCount + 1);
    cs.queryOffsets.push_back(0);

    CandidateDBEntry entry;
    for (size_t i = 0; i < entryCount; ++i) {
        if (reader.getByIndex(i, entry, 0)) {
            double best = 0.0;
            for (const SpeciesCandidate &candidate : entry.candidates) {
                best = std::max(best, model.score(candidate.idScore, entry.queryLength));
            }
            for (const SpeciesCandidate &candidate : entry.candidates) {
                auto inserted = cs.sp2idx.emplace(candidate.speciesId,
                                                  static_cast<uint32_t>(cs.speciesList.size()));
                if (inserted.second) {
                    cs.speciesList.push_back(candidate.speciesId);
                }
                const double weight = model.weight(model.score(candidate.idScore, entry.queryLength), best);
                Observation observation;
                observation.spIdx = inserted.first->second;
                observation.weight = static_cast<float>(weight);
                cs.obs.push_back(observation);
            }
            if (!entry.candidates.empty()) {
                ++cs.readsWithCandidates;
            }
        }
        // queryOffsets indexes obs with 32 bits; refuse rather than silently wrap.
        if (cs.obs.size() > static_cast<size_t>(UINT32_MAX)) {
            std::cerr << "Error: more than " << UINT32_MAX << " (read, candidate) pairs in the candidate DB."
                      << std::endl;
            return false;
        }
        cs.queryOffsets.push_back(static_cast<uint32_t>(cs.obs.size()));
    }
    cs.queriesWithCandidates = cs.readsWithCandidates;
    cs.totalMass = static_cast<double>(cs.readsWithCandidates);
    return !cs.speciesList.empty();
}

// ---------------------------------------------------------------------------
// Read groups (--read-groupings 1)
// ---------------------------------------------------------------------------
//
// The grouping step writes two text files into its output directory:
//   groupMap : one row per read, "<read id>\t<group id>". Read ids are 1-based
//              positions in the read file(s); group id 0 = the read is in no group.
//   groups   : one row per group, "<group id>\t<member read id>\t..." (any order).
// create-candidates keys its entries by 0-based read position, so read id r is
// candidate DB key r - 1. Both steps must have seen the same reads in the same
// order; the row count and the groups/groupMap cross-check below catch the
// obvious mismatches, nothing can catch a reordered input.

constexpr uint32_t GROUP_UNSET = UINT32_MAX;

struct ReadGrouping {
    std::vector<uint32_t> groupOfKey;   // candidate DB key -> group id (0 = ungrouped)
    size_t groupedReads = 0;
    size_t groupCount = 0;              // distinct non-zero group ids
};

// Parses the unsigned integers on `line` (tab or space separated, trailing
// separators allowed). Returns false on any other token.
bool parseUnsignedRow(const std::string &line, std::vector<uint64_t> &values) {
    values.clear();
    size_t i = 0;
    const size_t n = line.size();
    while (i < n) {
        while (i < n && (line[i] == '\t' || line[i] == ' ' || line[i] == '\r')) {
            ++i;
        }
        if (i >= n) {
            break;
        }
        if (!std::isdigit(static_cast<unsigned char>(line[i]))) {
            return false;
        }
        uint64_t value = 0;
        while (i < n && std::isdigit(static_cast<unsigned char>(line[i]))) {
            value = value * 10 + static_cast<uint64_t>(line[i] - '0');
            ++i;
        }
        values.push_back(value);
    }
    return true;
}

void openLargeTextFile(std::ifstream &in, std::vector<char> &buffer, const std::string &path) {
    buffer.resize(16 * 1024 * 1024);
    in.rdbuf()->pubsetbuf(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    in.open(path);
}

bool loadGroupMap(const std::string &path, size_t entryCount, ReadGrouping &grouping) {
    std::ifstream in;
    std::vector<char> ioBuffer;
    openLargeTextFile(in, ioBuffer, path);
    if (!in.is_open()) {
        std::cerr << "Error: could not open the read-to-group map " << path << "." << std::endl;
        return false;
    }
    std::cout << "Read-to-group map     : " << path << std::endl;

    grouping.groupOfKey.assign(entryCount, GROUP_UNSET);
    grouping.groupedReads = 0;
    size_t rows = 0;
    std::string line;
    std::vector<uint64_t> values;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        if (!parseUnsignedRow(line, values) || values.size() != 2) {
            std::cerr << "Error: malformed row " << (rows + 1) << " in " << path
                      << " (expected \"<read id>\\t<group id>\"): " << line << std::endl;
            return false;
        }
        ++rows;
        const uint64_t readId = values[0];
        const uint64_t groupId = values[1];
        if (readId == 0 || readId > entryCount) {
            std::cerr << "Error: " << path << " names read " << readId << ", but the candidate DB has "
                      << entryCount << " entries (read ids are 1-based)." << std::endl;
            std::cerr << "       The grouping and create-candidates must be run on the same reads in the same order."
                      << std::endl;
            return false;
        }
        if (groupId >= GROUP_UNSET) {
            std::cerr << "Error: group id " << groupId << " in " << path << " is out of range." << std::endl;
            return false;
        }
        uint32_t &slot = grouping.groupOfKey[readId - 1];
        if (slot != GROUP_UNSET) {
            std::cerr << "Error: read " << readId << " appears twice in " << path << "." << std::endl;
            return false;
        }
        slot = static_cast<uint32_t>(groupId);
        if (groupId != 0) {
            ++grouping.groupedReads;
        }
    }
    if (rows != entryCount) {
        std::cerr << "Error: " << path << " has " << rows << " reads but the candidate DB has " << entryCount
                  << " entries." << std::endl;
        std::cerr << "       Both must come from the same read file(s) in the same order." << std::endl;
        return false;
    }
    // rows == entryCount with distinct in-range ids means every key was set.

    std::vector<uint32_t> ids;
    ids.reserve(grouping.groupedReads);
    for (const uint32_t g : grouping.groupOfKey) {
        if (g != 0) {
            ids.push_back(g);
        }
    }
    std::sort(ids.begin(), ids.end());
    grouping.groupCount = static_cast<size_t>(std::unique(ids.begin(), ids.end()) - ids.begin());
    return true;
}

// The groups file repeats what groupMap says; reading it only guards against the
// two files coming from different runs.
bool checkGroupsFile(const std::string &path, size_t entryCount, const ReadGrouping &grouping) {
    std::ifstream in;
    std::vector<char> ioBuffer;
    openLargeTextFile(in, ioBuffer, path);
    if (!in.is_open()) {
        std::cout << "Warning: " << path << " is not readable; the group map is used unchecked." << std::endl;
        return true;
    }
    std::cout << "Group member list     : " << path << std::endl;

    size_t groups = 0;
    size_t members = 0;
    std::string line;
    std::vector<uint64_t> values;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        if (!parseUnsignedRow(line, values) || values.size() < 2) {
            std::cerr << "Error: malformed row " << (groups + 1) << " in " << path
                      << " (expected \"<group id>\\t<read id>...\"): " << line << std::endl;
            return false;
        }
        ++groups;
        const uint64_t groupId = values[0];
        for (size_t i = 1; i < values.size(); ++i) {
            const uint64_t readId = values[i];
            if (readId == 0 || readId > entryCount) {
                std::cerr << "Error: group " << groupId << " in " << path << " lists read " << readId
                          << ", but the candidate DB has " << entryCount << " entries." << std::endl;
                return false;
            }
            if (grouping.groupOfKey[readId - 1] != groupId) {
                std::cerr << "Error: read " << readId << " is in group " << groupId << " according to " << path
                          << " but in group " << grouping.groupOfKey[readId - 1]
                          << " according to the group map. The two files are from different runs." << std::endl;
                return false;
            }
            ++members;
        }
    }
    if (groups != grouping.groupCount || members != grouping.groupedReads) {
        std::cerr << "Error: " << path << " lists " << groups << " groups over " << members
                  << " reads, but the group map has " << grouping.groupCount << " groups over "
                  << grouping.groupedReads << " reads. The two files are from different runs." << std::endl;
        return false;
    }
    return true;
}

// Side information about the EM queries when reads are grouped.
struct GroupedQueries {
    uint32_t groupCount = 0;                   // queries [0, groupCount) are read groups, ascending group id
    std::vector<uint32_t> groupIds;            // group query -> group id
    std::vector<uint32_t> readQuery;           // candidate DB index -> EM query
    std::vector<uint32_t> queryReads;          // EM query -> reads it stands for (1 for a single read)
    std::vector<uint32_t> groupReadsWithCand;  // group query -> members with >= 1 candidate
    std::vector<uint64_t> groupLength;         // group query -> summed length of its readable members
    std::vector<float> obsMeanScore;           // mean idScore of obs[0 .. queryOffsets[groupCount])
    size_t maxGroupReads = 0;
};

// Pools the candidates of every read group into one EM query. The score of a
// group for a species is the sum of its members' scores (ScoreModel::score) for
// that species divided by the group's read count (members without candidates count
// in the divisor), and the observation weight is ScoreModel::weight of that score
// against the group's best, exactly as for a single read. Reads in no group become
// single-read queries after the group queries.
bool loadGroupedObservations(
    CandidateDBReader &reader,
    size_t entryCount,
    const LocalParameters &par,
    const ReadGrouping &grouping,
    CandidateSet &cs,
    GroupedQueries &gq)
{
    const ScoreModel model(par);

    // Group ids -> compact query indices, ascending by group id.
    {
        std::vector<uint32_t> ids;
        ids.reserve(grouping.groupedReads);
        for (const uint32_t g : grouping.groupOfKey) {
            if (g != 0) {
                ids.push_back(g);
            }
        }
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        gq.groupIds.swap(ids);
    }
    gq.groupCount = static_cast<uint32_t>(gq.groupIds.size());
    gq.readQuery.assign(entryCount, 0);
    gq.queryReads.assign(gq.groupCount, 0);
    gq.groupReadsWithCand.assign(gq.groupCount, 0);
    gq.groupLength.assign(gq.groupCount, 0);

    // Pass 1: every read's raw (species, score) pairs in candidate DB order, and
    // the EM query each read belongs to.
    std::vector<Observation> raw;     // weight holds the raw ScoreModel::score here
    std::vector<uint32_t> rawOffsets;
    rawOffsets.reserve(entryCount + 1);
    rawOffsets.push_back(0);

    CandidateDBEntry entry;
    for (size_t i = 0; i < entryCount; ++i) {
        const bool readable = reader.getByIndex(i, entry, 0);
        uint32_t groupId = 0;
        if (readable) {
            if (entry.queryId >= grouping.groupOfKey.size()) {
                std::cerr << "Error: candidate DB key " << entry.queryId << " has no row in the group map ("
                          << grouping.groupOfKey.size() << " reads)." << std::endl;
                return false;
            }
            groupId = grouping.groupOfKey[entry.queryId];
        }

        uint32_t q;
        if (groupId != 0) {
            q = static_cast<uint32_t>(std::lower_bound(gq.groupIds.begin(), gq.groupIds.end(), groupId)
                                      - gq.groupIds.begin());
            ++gq.queryReads[q];
        } else {
            // Ungrouped (or unreadable) entries are single-read queries.
            q = static_cast<uint32_t>(gq.queryReads.size());
            gq.queryReads.push_back(1);
        }
        gq.readQuery[i] = q;

        if (readable) {
            if (q < gq.groupCount) {
                gq.groupLength[q] += entry.queryLength;
            }
            for (const SpeciesCandidate &candidate : entry.candidates) {
                auto inserted = cs.sp2idx.emplace(candidate.speciesId,
                                                  static_cast<uint32_t>(cs.speciesList.size()));
                if (inserted.second) {
                    cs.speciesList.push_back(candidate.speciesId);
                }
                Observation observation;
                observation.spIdx = inserted.first->second;
                observation.weight = static_cast<float>(model.score(candidate.idScore, entry.queryLength));
                raw.push_back(observation);
            }
            if (!entry.candidates.empty()) {
                ++cs.readsWithCandidates;
                if (q < gq.groupCount) {
                    ++gq.groupReadsWithCand[q];
                }
            }
        }
        if (raw.size() > static_cast<size_t>(UINT32_MAX)) {
            std::cerr << "Error: more than " << UINT32_MAX << " (read, candidate) pairs in the candidate DB."
                      << std::endl;
            return false;
        }
        rawOffsets.push_back(static_cast<uint32_t>(raw.size()));
    }
    if (cs.speciesList.empty()) {
        return false;
    }

    const size_t queryCount = gq.queryReads.size();
    for (uint32_t g = 0; g < gq.groupCount; ++g) {
        gq.maxGroupReads = std::max<size_t>(gq.maxGroupReads, gq.queryReads[g]);
    }

    // Pass 2: bucket the raw pairs by query (counting sort keeps the read order
    // inside a query, so the result does not depend on the thread count).
    std::vector<uint32_t> bucketOffsets(queryCount + 1, 0);
    for (size_t i = 0; i < entryCount; ++i) {
        bucketOffsets[gq.readQuery[i] + 1] += rawOffsets[i + 1] - rawOffsets[i];
    }
    for (size_t q = 0; q < queryCount; ++q) {
        bucketOffsets[q + 1] += bucketOffsets[q];
    }
    std::vector<Observation> pooled(raw.size());
    {
        std::vector<uint32_t> cursor(bucketOffsets.begin(), bucketOffsets.end() - 1);
        for (size_t i = 0; i < entryCount; ++i) {
            uint32_t &dst = cursor[gq.readQuery[i]];
            for (uint32_t j = rawOffsets[i]; j < rawOffsets[i + 1]; ++j) {
                pooled[dst++] = raw[j];
            }
        }
    }
    raw.clear();
    raw.shrink_to_fit();
    rawOffsets.clear();
    rawOffsets.shrink_to_fit();

    // Pass 3: inside each query, merge the pairs of one species into its mean
    // score over the query's reads. Sorting by species index first makes the
    // merge a single sweep and the observation order canonical.
    std::vector<uint32_t> mergedLen(queryCount, 0);
#ifdef OPENMP
#pragma omp parallel for schedule(dynamic, 4096) shared(pooled, bucketOffsets, mergedLen, gq, queryCount)
#endif
    for (size_t q = 0; q < queryCount; ++q) {
        const uint32_t begin = bucketOffsets[q];
        const uint32_t end = bucketOffsets[q + 1];
        if (begin == end) {
            continue;
        }
        std::sort(pooled.begin() + begin, pooled.begin() + end,
                  [](const Observation &a, const Observation &b) { return a.spIdx < b.spIdx; });
        const double reads = static_cast<double>(gq.queryReads[q]);
        uint32_t w = begin;
        for (uint32_t j = begin; j < end;) {
            const uint32_t s = pooled[j].spIdx;
            double sum = 0.0;
            while (j < end && pooled[j].spIdx == s) {
                sum += static_cast<double>(pooled[j].weight);
                ++j;
            }
            pooled[w].spIdx = s;
            pooled[w].weight = static_cast<float>(sum / reads);   // mean score per read
            ++w;
        }
        mergedLen[q] = w - begin;
    }

    // Pass 4: compact, and turn the mean scores into EM weights. The group table
    // keeps each group's mean idScore per species; in mode 1 that is the summed
    // match score over the members' summed length.
    cs.queryOffsets.assign(queryCount + 1, 0);
    gq.obsMeanScore.clear();
    size_t dst = 0;
    for (size_t q = 0; q < queryCount; ++q) {
        cs.queryOffsets[q] = static_cast<uint32_t>(dst);
        const uint32_t begin = bucketOffsets[q];
        const uint32_t len = mergedLen[q];
        double best = 0.0;
        for (uint32_t k = 0; k < len; ++k) {
            best = std::max(best, static_cast<double>(pooled[begin + k].weight));
        }
        for (uint32_t k = 0; k < len; ++k) {
            const float mean = pooled[begin + k].weight;
            const uint32_t spIdx = pooled[begin + k].spIdx;
            pooled[dst].spIdx = spIdx;
            pooled[dst].weight = static_cast<float>(model.weight(static_cast<double>(mean), best));
            if (q < gq.groupCount) {
                float meanIdScore = mean;
                if (model.mode != 0) {
                    meanIdScore = gq.groupLength[q] == 0
                        ? 0.0f
                        : static_cast<float>(static_cast<double>(mean) * gq.queryReads[q]
                                             / static_cast<double>(gq.groupLength[q]));
                }
                gq.obsMeanScore.push_back(meanIdScore);
            }
            ++dst;
        }
    }
    cs.queryOffsets[queryCount] = static_cast<uint32_t>(dst);
    pooled.resize(dst);
    pooled.shrink_to_fit();
    cs.obs.swap(pooled);

    if (par.groupWeight != 0) {
        cs.queryMass = gq.queryReads;
    } else {
        cs.queryMass.clear();
    }
    cs.queriesWithCandidates = 0;
    cs.totalMass = 0.0;
    for (size_t q = 0; q < queryCount; ++q) {
        if (cs.queryOffsets[q + 1] > cs.queryOffsets[q]) {
            ++cs.queriesWithCandidates;
            cs.totalMass += cs.massOf(q);
        }
    }
    return true;
}

// ---------------------------------------------------------------------------
// Per-species length normalization (representative genome size)
// ---------------------------------------------------------------------------

// Reads <DB dir>/species2genomeSize.tsv, which build writes one row per species:
//   <internal species id>\t<original taxID>\t<representative genome length (nt)>
// The representative is a single assembly (the one named for the species, else the
// most contiguous one near the median length), so the size is that of one genome.
// Unlike the species' summed distinct k-mers it does not grow with the number of
// assemblies the DB holds for the species.
bool loadGenomeSizes(
    const std::string &dbDir,
    std::unordered_map<TaxID, uint64_t> &sp2genomeSize)
{
    const std::string fileName = dbDir + "/species2genomeSize.tsv";
    std::ifstream in(fileName);
    if (!in.is_open()) {
        return false;
    }

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        const size_t tab1 = line.find('\t');
        if (tab1 == std::string::npos) {
            continue;
        }
        const size_t tab2 = line.find('\t', tab1 + 1);
        if (tab2 == std::string::npos) {
            continue;
        }
        // Exception-free parsing (the project is built with -fno-exceptions).
        const std::string spIdStr = line.substr(0, tab1);
        const std::string sizeStr = line.substr(tab2 + 1);
        char *endPtr = nullptr;
        const unsigned long long spId = std::strtoull(spIdStr.c_str(), &endPtr, 10);
        if (endPtr == spIdStr.c_str()) {
            continue;
        }
        const unsigned long long genomeSize = std::strtoull(sizeStr.c_str(), &endPtr, 10);
        if (endPtr == sizeStr.c_str()) {
            continue;
        }
        sp2genomeSize[static_cast<TaxID>(spId)] = static_cast<uint64_t>(genomeSize);
    }
    return true;
}

// lengthFactor is the 1/L of P(read | species) = score^p / L: L is the
// representative genome size; needs <DB dir>/species2genomeSize.tsv.
std::vector<double> buildLengthFactors(
    const std::string &dbDir,
    const CandidateSet &cs)
{
    std::vector<double> lengthFactor(cs.speciesList.size(), 1.0);

    const std::string fileName = dbDir + "/species2genomeSize.tsv";
    std::unordered_map<TaxID, uint64_t> sp2genomeSize;
    if (!loadGenomeSizes(dbDir, sp2genomeSize)) {
        std::cout << "species2genomeSize.tsv: NOT USED (" << fileName << " not found); "
                  << "length factor = 1 for every species" << std::endl;
        return lengthFactor;
    }

    std::vector<size_t> missingIdx;
    std::vector<double> knownFactors;
    knownFactors.reserve(cs.speciesList.size());
    for (size_t i = 0; i < cs.speciesList.size(); ++i) {
        const auto it = sp2genomeSize.find(cs.speciesList[i]);
        if (it == sp2genomeSize.end() || it->second == 0) {
            missingIdx.push_back(i);
            continue;
        }
        lengthFactor[i] = 1.0 / static_cast<double>(it->second);
        knownFactors.push_back(lengthFactor[i]);
    }

    // Unknown genome size: a 0.0 factor would silently delete the species, and 1.0
    // would weigh it ~genome-size times above every sized species, letting it take
    // every read it competes for. The median factor of the sized species is neutral.
    // With no sized species at all, every factor stays 1.0 (no normalization).
    double fillFactor = 1.0;
    if (!knownFactors.empty()) {
        const size_t mid = knownFactors.size() / 2;
        std::nth_element(knownFactors.begin(), knownFactors.begin() + mid, knownFactors.end());
        fillFactor = knownFactors[mid];
    }
    for (const size_t i : missingIdx) {
        lengthFactor[i] = fillFactor;
    }

    if (knownFactors.empty()) {
        std::cout << "species2genomeSize.tsv: NOT USED (" << fileName << " has no candidate species); "
                  << "length factor = 1 for every species" << std::endl;
        return lengthFactor;
    }
    std::cout << "species2genomeSize.tsv: USED (" << fileName << "); length factor = 1/genome size for "
              << knownFactors.size() << "/" << cs.speciesList.size() << " species";
    if (!missingIdx.empty()) {
        std::cout << ", the median factor " << fillFactor << " for the " << missingIdx.size()
                  << " not in the file";
    }
    std::cout << std::endl;
    return lengthFactor;
}


// ---------------------------------------------------------------------------
// EM
// ---------------------------------------------------------------------------

constexpr double LL_FLOOR = 1e-300;

// Mass-weighted mean log-likelihood: a query standing for n reads counts n times.
double meanLogLikelihood(
    const CandidateSet &cs,
    const std::vector<double> &theta,
    const std::vector<double> &lengthFactor,
    double alpha)
{
    const size_t queryCnt = cs.queryCount();
    double total = 0.0;
#ifdef OPENMP
#pragma omp parallel for schedule(static) reduction(+:total) \
        shared(cs, theta, lengthFactor, alpha, queryCnt)
#endif
    for (size_t q = 0; q < queryCnt; ++q) {
        const uint32_t begin = cs.queryOffsets[q];
        const uint32_t end = cs.queryOffsets[q + 1];
        if (begin == end) {
            continue;
        }
        double denom = 0.0;
        for (uint32_t j = begin; j < end; ++j) {
            const uint32_t s = cs.obs[j].spIdx;
            denom += static_cast<double>(cs.obs[j].weight)
                     * std::pow(theta[s], alpha)
                     * lengthFactor[s];
        }
        total += cs.massOf(q) * std::log(std::max(denom, LL_FLOOR));
    }
    return (cs.totalMass > 0.0)
        ? total / cs.totalMass
        : 0.0;
}

// The E-step: adds each query's mass, split over its candidates by posterior, into out.
// Returns the summed log-likelihood of theta.
double addPosteriorMass(
    const CandidateSet &cs,
    const std::vector<double> &theta,
    const std::vector<double> &lengthFactor,
    double alpha,
    std::vector<double> &out)
{
    const size_t queryCnt = cs.queryCount();
    double llTotal = 0.0;

#ifdef OPENMP
#pragma omp parallel shared(cs, theta, lengthFactor, out, alpha, queryCnt, llTotal)
#endif
    {
        std::vector<double> local(out.size(), 0.0);
        std::vector<double> weights;
        double llLocal = 0.0;
#ifdef OPENMP
#pragma omp for schedule(static)
#endif
        for (size_t q = 0; q < queryCnt; ++q) {
            const uint32_t begin = cs.queryOffsets[q];
            const uint32_t end = cs.queryOffsets[q + 1];
            if (begin == end) {
                continue;
            }
            weights.clear();
            double denom = 0.0;
            for (uint32_t j = begin; j < end; ++j) {
                const uint32_t s = cs.obs[j].spIdx;
                const double weight = static_cast<double>(cs.obs[j].weight)
                                      * std::pow(theta[s], alpha)
                                      * lengthFactor[s];
                weights.push_back(weight);
                denom += weight;
            }
            const double mass = cs.massOf(q);
            llLocal += mass * std::log(std::max(denom, LL_FLOOR));
            if (denom <= 0.0) {
                continue;
            }
            for (uint32_t j = begin; j < end; ++j) {
                local[cs.obs[j].spIdx] += mass * (weights[j - begin] / denom);
            }
        }
#ifdef OPENMP
#pragma omp critical
#endif
        {
            for (size_t s = 0; s < local.size(); ++s) {
                out[s] += local[s];
            }
            llTotal += llLocal;
        }
    }
    return llTotal;
}

// One EM update. Returns the mean log-likelihood of the INPUT theta, which the
// per-query denominators give away for free.
double emStep(
    const CandidateSet &cs,
    const std::vector<double> &theta,
    const std::vector<double> &lengthFactor,
    const std::vector<double> &priorTerm,
    double alpha,
    std::vector<double> &out)
{
    out = priorTerm;
    const double llTotal = addPosteriorMass(cs, theta, lengthFactor, alpha, out);
    normalize(out);
    return (cs.totalMass > 0.0)
        ? llTotal / cs.totalMass
        : 0.0;
}

// Read mass per species: the reads (group members, with --group-weight 1) the final theta
// gives it by posterior -- theta's own share of R without the uniform prior, which lifts
// every species, read or not, by phi / (S (1 + phi)).
std::vector<double> readMassOf(
    const CandidateSet &cs,
    const std::vector<double> &theta,
    const std::vector<double> &lengthFactor)
{
    std::vector<double> mass(theta.size(), 0.0);
    addPosteriorMass(cs, theta, lengthFactor, ABUNDANCE_EXPONENT, mass);
    return mass;
}

// ---------------------------------------------------------------------------
// Breadth
// ---------------------------------------------------------------------------
//
// mmseqs em-abundance's breadth (expectedCoveredLength / target length) on Metabuli's k-mer
// positions. A species' genome is cut into B = min(genome size, 65535) position bins (a k-mer
// at genome position p has posId p * B / size + 1, so a bin is size / B bp). A read covers the
// bins of its k-mers matching the species, and is the species' with probability gamma, its
// posterior on the species (a grouped read's is its group's):
//   breadth = sum_bins [1 - prod_{reads covering the bin} (1 - gamma)] / B
// the expected fraction of the genome the species' reads cover. The filter compares it with
// what the same reads would cover placed uniformly at random, a read covering c bins then
// covering any one bin with probability gamma * c / B:
//   expected breadth = 1 - prod_reads (1 - gamma * c / B)
//   breadth ratio    = breadth / expected breadth
// About 1 for reads spread over the genome, whatever their number (a single read gives exactly
// 1); low for reads piled on a few regions.

constexpr uint64_t MAX_POSITION_BINS = 65535;   // posIds are 16 bit
constexpr double NO_BREADTH = -1.0;             // breadth not evaluable

struct Breadth {
    // Per species; NO_BREADTH without a genome size or positioned reads.
    std::vector<double> value;      // observed
    std::vector<double> expected;   // reads placed at random
    std::vector<double> ratio;      // value / expected
    bool anyPosition = false;       // the candidate DB holds k-mer positions
};

// One position bin of one read's candidate, for the breadth pass.
struct BinHit {
    uint32_t spIdx;
    uint16_t bin;   // posId - 1
    double gamma;
};

// The bins one read's candidate covers, for the expected breadth.
struct ReadSpan {
    uint32_t spIdx;
    uint32_t binCnt;
    double gamma;
};

Breadth breadthOf(
    CandidateDBReader &reader,
    size_t entryCount,
    const CandidateSet &cs,
    const GroupedQueries *gq,
    const std::vector<double> &theta,
    const std::vector<double> &lengthFactor,
    const std::unordered_map<TaxID, uint64_t> &sp2genomeSize)
{
    const size_t speciesCnt = cs.speciesList.size();
    const size_t queryCnt = cs.queryCount();
    std::vector<uint64_t> binCnt(speciesCnt, 0);   // 0: no genome size, not evaluable
    for (size_t s = 0; s < speciesCnt; ++s) {
        const auto it = sp2genomeSize.find(cs.speciesList[s]);
        if (it != sp2genomeSize.end() && it->second > 0) {
            binCnt[s] = std::min(it->second, MAX_POSITION_BINS);
        }
    }

    std::vector<double> denom(queryCnt, 0.0);
#ifdef OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (size_t q = 0; q < queryCnt; ++q) {
        for (uint32_t j = cs.queryOffsets[q]; j < cs.queryOffsets[q + 1]; ++j) {
            const uint32_t s = cs.obs[j].spIdx;
            denom[q] += static_cast<double>(cs.obs[j].weight) * std::pow(theta[s], ABUNDANCE_EXPONENT)
                        * lengthFactor[s];
        }
    }

    // log prod (1 - gamma) per covered bin of each species, and log prod (1 - gamma * c / B) over
    // its reads.
    std::vector<std::unordered_map<uint16_t, double>> logUncovered(speciesCnt);
    std::vector<double> logExpectedUncovered(speciesCnt, 0.0);
    Breadth result;
    std::vector<std::vector<BinHit>> chunk;
    std::vector<std::vector<ReadSpan>> chunkSpans;
    for (size_t chunkStart = 0; chunkStart < entryCount; chunkStart += OUTPUT_CHUNK) {
        const size_t chunkEnd = std::min(entryCount, chunkStart + OUTPUT_CHUNK);
        chunk.assign(chunkEnd - chunkStart, std::vector<BinHit>());
        chunkSpans.assign(chunkEnd - chunkStart, std::vector<ReadSpan>());
        bool chunkHasPosition = false;
#ifdef OPENMP
#pragma omp parallel shared(reader, cs, gq, theta, lengthFactor, denom, binCnt, chunk, chunkSpans, chunkStart, \
        chunkEnd) reduction(||:chunkHasPosition)
#endif
        {
            int threadIdx = 0;
#ifdef OPENMP
            threadIdx = omp_get_thread_num();
#endif
            CandidateDBEntry entry;
#ifdef OPENMP
#pragma omp for schedule(dynamic, 256)
#endif
            for (size_t i = chunkStart; i < chunkEnd; ++i) {
                if (!reader.getByIndex(i, entry, threadIdx)) {
                    continue;
                }
                const uint32_t q = gq != nullptr ? gq->readQuery[i] : static_cast<uint32_t>(i);
                if (denom[q] <= 0.0) {
                    continue;
                }
                for (const SpeciesCandidate &candidate : entry.candidates) {
                    // Sorted and deduplicated; 0 ("no position") entries sit at the front.
                    const auto first = std::upper_bound(candidate.kmerPositions.begin(),
                                                        candidate.kmerPositions.end(), uint16_t(0));
                    if (first == candidate.kmerPositions.end()) {
                        continue;
                    }
                    chunkHasPosition = true;
                    const uint32_t sp = cs.sp2idx.at(candidate.speciesId);
                    if (binCnt[sp] == 0) {
                        continue;
                    }
                    double weight = 0.0;
                    for (uint32_t j = cs.queryOffsets[q]; j < cs.queryOffsets[q + 1]; ++j) {
                        if (cs.obs[j].spIdx == sp) {
                            weight = static_cast<double>(cs.obs[j].weight);
                            break;
                        }
                    }
                    const double gamma = std::min(1.0, weight * std::pow(theta[sp], ABUNDANCE_EXPONENT)
                                                           * lengthFactor[sp] / denom[q]);
                    if (gamma <= 0.0) {
                        continue;
                    }
                    uint32_t covered = 0;
                    for (auto it = first; it != candidate.kmerPositions.end() && *it <= binCnt[sp]; ++it) {
                        chunk[i - chunkStart].push_back(BinHit{sp, static_cast<uint16_t>(*it - 1), gamma});
                        ++covered;
                    }
                    if (covered > 0) {
                        chunkSpans[i - chunkStart].push_back(ReadSpan{sp, covered, gamma});
                    }
                }
            }
        }
        result.anyPosition = result.anyPosition || chunkHasPosition;

        // Each thread owns the species of its residue and takes the reads in order, so every
        // product multiplies its terms in the same order at any thread count.
#ifdef OPENMP
#pragma omp parallel shared(chunk, chunkSpans, logUncovered, logExpectedUncovered, binCnt)
#endif
        {
            size_t threadIdx = 0;
            size_t threadCnt = 1;
#ifdef OPENMP
            threadIdx = static_cast<size_t>(omp_get_thread_num());
            threadCnt = static_cast<size_t>(omp_get_num_threads());
#endif
            for (const std::vector<BinHit> &hits : chunk) {
                for (const BinHit &hit : hits) {
                    if (hit.spIdx % threadCnt != threadIdx) {
                        continue;
                    }
                    // log1p(-1) = -inf: a read certainly on the species covers its bins.
                    logUncovered[hit.spIdx][hit.bin] += std::log1p(-hit.gamma);
                }
            }
            for (const std::vector<ReadSpan> &spans : chunkSpans) {
                for (const ReadSpan &span : spans) {
                    if (span.spIdx % threadCnt != threadIdx) {
                        continue;
                    }
                    logExpectedUncovered[span.spIdx] += std::log1p(
                        -span.gamma * static_cast<double>(span.binCnt) / static_cast<double>(binCnt[span.spIdx]));
                }
            }
        }
    }

    result.value.assign(speciesCnt, NO_BREADTH);
    result.expected.assign(speciesCnt, NO_BREADTH);
    result.ratio.assign(speciesCnt, NO_BREADTH);
#ifdef OPENMP
#pragma omp parallel for schedule(dynamic, 64)
#endif
    for (size_t s = 0; s < speciesCnt; ++s) {
        if (logUncovered[s].empty()) {
            continue;
        }
        // Summed in bin order, independent of the hash map's layout.
        std::vector<std::pair<uint16_t, double>> bins(logUncovered[s].begin(), logUncovered[s].end());
        std::sort(bins.begin(), bins.end());
        double covered = 0.0;
        for (const auto &bin : bins) {
            covered += 1.0 - std::exp(bin.second);
        }
        result.value[s] = covered / static_cast<double>(binCnt[s]);
        result.expected[s] = 1.0 - std::exp(logExpectedUncovered[s]);
        if (result.expected[s] > 0.0) {
            result.ratio[s] = result.value[s] / result.expected[s];
        }
    }
    return result;
}

// removed (optional): species taken out of the model; they get no prior and start at 0, so
// they stay at 0. startTheta (optional): the theta to start from (a refit after removing species).
std::vector<double> runEm(
    const CandidateSet &cs,
    const std::vector<double> &lengthFactor,
    const LocalParameters &par,
    const std::vector<char> *removed = nullptr,
    const std::vector<double> *startTheta = nullptr)
{
    const size_t speciesCnt = cs.speciesList.size();
    size_t activeCnt = speciesCnt;
    if (removed != nullptr) {
        activeCnt -= static_cast<size_t>(std::count_if(removed->begin(), removed->end(),
                                                       [](char r) { return r != 0; }));
    }
    if (activeCnt == 0) {
        return std::vector<double>(speciesCnt, 0.0);
    }

    // Uniform Dirichlet pseudocount, constant across iterations and species.
    // Expressed as a fraction of the total read mass rather than as an absolute
    // count, so it does not need retuning per sample:
    //   priorTerm[s] = phi * R / S,  total prior mass = phi * R
    // With phi = 0 the update is plain EM.
    const double uniformTerm =
        (activeCnt > 0)
            ? std::max(0.0, par.priorMass) * cs.totalMass
                  / static_cast<double>(activeCnt)
            : 0.0;
    std::vector<double> priorTerm(speciesCnt, uniformTerm);

    std::vector<double> x0(speciesCnt, 1.0 / static_cast<double>(activeCnt));
    if (startTheta != nullptr) {
        x0 = *startTheta;
    }
    if (removed != nullptr) {
        for (size_t s = 0; s < speciesCnt; ++s) {
            if ((*removed)[s]) {
                priorTerm[s] = 0.0;
                x0[s] = 0.0;
            }
        }
    }
    if (startTheta != nullptr) {
        normalize(x0);
    }
    std::vector<double> x1(speciesCnt, 0.0);
    std::vector<double> x2(speciesCnt, 0.0);
    std::vector<double> xNew(speciesCnt, 0.0);

    const time_t start = time(nullptr);
    int iterationsRun = 0;
    bool converged = false;
    int backtracks = 0;     // aggressive steps halved back towards -1
    int fallbacks = 0;      // iterations that ended up at the plain double-EM point
    std::vector<double> r(speciesCnt);
    std::vector<double> v(speciesCnt);
    for (int iter = 0; iter < par.maxIter; ++iter) {
        iterationsRun = iter + 1;

        // SQUAREM: two EM steps, then extrapolate along their difference.
        // Both calls hand back the log-likelihood of their input for free.
        emStep(cs, x0, lengthFactor, priorTerm, ABUNDANCE_EXPONENT, x1);
        const double llx1 = emStep(cs, x1, lengthFactor, priorTerm, ABUNDANCE_EXPONENT, x2);

        double normR = 0.0, normV = 0.0;
        for (size_t i = 0; i < speciesCnt; ++i) {
            r[i] = x1[i] - x0[i];
            v[i] = x2[i] - x1[i] - r[i];
            normR += r[i] * r[i];
            normV += v[i] * v[i];
        }
        normR = std::sqrt(normR);
        normV = std::sqrt(normV);
        double accel = (normV == 0.0) ? -1.0 : -(normR / normV);
        accel = std::max(SQUAREM_STEP_MIN, std::min(SQUAREM_STEP_MAX, accel));

        bool accepted = false;
        for (int attempt = 0; attempt < SQUAREM_MAX_BACKTRACK; ++attempt) {
            bool leftSimplex = false;
            for (size_t i = 0; i < speciesCnt; ++i) {
                xNew[i] = x0[i] - 2.0 * accel * r[i] + accel * accel * v[i];
                if (xNew[i] < 0.0) {
                    leftSimplex = true;
                    break;
                }
            }
            if (!leftSimplex) {
                normalize(xNew);
                if (meanLogLikelihood(cs, xNew, lengthFactor, ABUNDANCE_EXPONENT) >= llx1) {
                    accepted = true;
                    break;
                }
            }
            if (accel >= -1.0) {
                break;              // already at the plain double-EM step
            }
            accel = std::min(-1.0, (accel - 1.0) / 2.0);
            ++backtracks;
        }
        if (!accepted) {
            xNew = x2;
            accel = -1.0;
            ++fallbacks;
        }

        double change = 0.0;
        for (size_t i = 0; i < speciesCnt; ++i) {
            change = std::max(change, std::fabs(xNew[i] - x0[i]));
        }
        x0.swap(xNew);

        std::cout << "  iteration " << iterationsRun << ": step=" << accel
                  << " change=" << change << std::endl;
        if (change < par.tol && iterationsRun >= EM_MIN_ITER) {
            std::cout << "Converged after       : " << iterationsRun << " iterations" << std::endl;
            converged = true;
            break;
        }
    }
    std::cout << "EM steps              : " << (2 * iterationsRun) << " (2 per iteration)"
              << ", SQUAREM backtracks " << backtracks
              << ", double-EM fallbacks " << fallbacks << "/" << iterationsRun << std::endl;
    std::cout << "EM time               : " << double(time(nullptr) - start) << " s" << std::endl;
    if (!converged) {
        std::cout << "Warning: hit --max-iter (" << par.maxIter << ") without converging to --tol "
                  << par.tol << "." << std::endl;
    }
    return x0;
}

void printAbundanceDistribution(const std::vector<double> &theta) {
    if (theta.empty()) {
        return;
    }
    std::vector<double> values = theta;
    std::sort(values.begin(), values.end());
    auto quantile = [&values](double q) {
        return values[static_cast<size_t>(q * static_cast<double>(values.size() - 1))];
    };
    const std::ios_base::fmtflags flags = std::cout.flags();
    const std::streamsize precision = std::cout.precision();
    std::cout << std::fixed << std::setprecision(8);
    std::cout << "Abundance distribution: min=" << values.front()
              << " p50=" << quantile(0.50)
              << " p90=" << quantile(0.90)
              << " p99=" << quantile(0.99)
              << " max=" << values.back() << std::endl;
    std::cout.flags(flags);
    std::cout.precision(precision);
}

// ---------------------------------------------------------------------------
// Reclassification + output
// ---------------------------------------------------------------------------

// Turns a query's unnormalized per-species scores into a taxon: species are taken
// best-first until their normalized posteriors sum to cumulativeThreshold, and the
// LCA of those species is the answer. `selected` receives them best-first.
// Returns false when nothing can be assigned.
bool resolvePosterior(
    std::vector<std::pair<TaxID, double>> &scores,
    double denom,
    double cumulativeThreshold,
    TaxonomyWrapper *taxonomy,
    std::vector<TaxID> &selected,
    TaxID &classification,
    double &posteriorSum)
{
    classification = 0;
    posteriorSum = 0.0;
    selected.clear();
    if (denom <= 0.0 || scores.empty()) {
        return false;
    }

    for (auto &entryScore : scores) {
        entryScore.second /= denom;
    }
    std::sort(scores.begin(), scores.end(),
              [](const std::pair<TaxID, double> &a, const std::pair<TaxID, double> &b) {
                  if (a.second != b.second) {
                      return a.second > b.second;
                  }
                  return a.first < b.first; // deterministic tie-break
              });

    double sum = 0.0;
    for (size_t i = 0; i < scores.size() && sum < cumulativeThreshold; ++i) {
        sum += scores[i].second;
        selected.push_back(scores[i].first);
    }
    if (selected.empty()) {
        return false;
    }

    const TaxonNode *lca = taxonomy->LCA(selected);
    if (lca == nullptr) {
        selected.clear();
        return false;
    }
    classification = lca->taxId;
    posteriorSum = sum;
    return true;
}

// An output row with the read's name and length and no classification.
void unclassifiedRead(const CandidateDBEntry &entry, Query &query) {
    query.name = entry.queryName;
    query.queryLength = static_cast<int>(entry.queryLength);
    query.queryLength2 = 0;
    query.classification = 0;
    query.idScore = 0.0f;
    query.eValue = -1.0f;
    query.taxCnt.clear();
}

// theta holds the species that survived the filter only; the others are not candidates.
void reclassifyRead(
    const CandidateDBEntry &entry,
    const std::unordered_map<TaxID, double> &theta,
    const std::unordered_map<TaxID, double> &lengthFactor,
    double cumulativeThreshold,
    const ScoreModel &model,
    TaxonomyWrapper *taxonomy,
    Query &query,
    std::vector<std::pair<TaxID, double>> &scratchScores,
    std::vector<TaxID> &scratchSpecies)
{
    unclassifiedRead(entry, query);

    scratchScores.clear();
    double denom = 0.0;
    // The best is over every candidate, as in the EM, not only the ones kept here.
    double best = 0.0;
    for (const SpeciesCandidate &candidate : entry.candidates) {
        best = std::max(best, model.score(candidate.idScore, entry.queryLength));
    }
    for (const SpeciesCandidate &candidate : entry.candidates) {
        auto thetaIt = theta.find(candidate.speciesId);
        if (thetaIt == theta.end()) {
            continue;
        }
        auto lfIt = lengthFactor.find(candidate.speciesId);
        const double lf = (lfIt == lengthFactor.end()) ? 1.0 : lfIt->second;
        const double weight = model.weight(model.score(candidate.idScore, entry.queryLength), best);
        const double score = thetaIt->second * weight * lf;
        if (score <= 0.0) {
            continue;
        }
        denom += score;
        scratchScores.emplace_back(candidate.speciesId, score);
    }

    TaxID classification = 0;
    double sum = 0.0;
    if (!resolvePosterior(scratchScores, denom, cumulativeThreshold, taxonomy,
                          scratchSpecies, classification, sum)) {
        return;
    }
    query.classification = classification;
    query.idScore = static_cast<float>(sum);

    for (const SpeciesCandidate &candidate : entry.candidates) {
        if (std::find(scratchSpecies.begin(), scratchSpecies.end(), candidate.speciesId)
                == scratchSpecies.end()) {
            continue;
        }
        if (candidate.speciesId == scratchSpecies[0]) {
            query.eValue = static_cast<float>(std::exp(static_cast<double>(candidate.logE)));
        }
        for (const auto &taxCount : candidate.taxCnt) {
            query.taxCnt[taxCount.first] += static_cast<int>(taxCount.second);
        }
    }
}

// Per-query result of the grouped reclassification.
struct QueryAssignments {
    std::vector<TaxID> classification;   // 0 = unclassified
    std::vector<float> score;            // summed posterior of the selected species
    std::vector<uint32_t> selectedCount; // selected species of query q live at
    std::vector<TaxID> selected;         //   selected[queryOffsets[q] .. + selectedCount[q]), best first
};

// Classifies every EM query (group or single read) from its pooled observations,
// the grouped counterpart of reclassifyRead. A member read whose own idScore is at
// or below --group-max-idscore then inherits the result, which is the point of
// grouping: a read whose own candidates are weak, or absent, is labelled by the
// reads it overlaps with. Members above it keep their per-read reclassification.
// Species removed by the filter are not candidates; a group is classified from the
// species it has left.
void assignQueries(
    const CandidateSet &cs,
    const std::vector<double> &theta,
    const std::vector<double> &lengthFactor,
    const std::vector<char> &dropped,
    double cumulativeThreshold,
    TaxonomyWrapper *taxonomy,
    QueryAssignments &qa)
{
    const size_t queryCnt = cs.queryCount();
    qa.classification.assign(queryCnt, 0);
    qa.score.assign(queryCnt, 0.0f);
    qa.selectedCount.assign(queryCnt, 0);
    qa.selected.assign(cs.obs.size(), 0);

#ifdef OPENMP
#pragma omp parallel shared(cs, theta, lengthFactor, dropped, cumulativeThreshold, taxonomy, qa, queryCnt)
#endif
    {
        std::vector<std::pair<TaxID, double>> scores;
        std::vector<TaxID> selected;
#ifdef OPENMP
#pragma omp for schedule(dynamic, 1024)
#endif
        for (size_t q = 0; q < queryCnt; ++q) {
            const uint32_t begin = cs.queryOffsets[q];
            const uint32_t end = cs.queryOffsets[q + 1];
            if (begin == end) {
                continue;
            }
            scores.clear();
            double denom = 0.0;
            for (uint32_t j = begin; j < end; ++j) {
                const uint32_t s = cs.obs[j].spIdx;
                if (dropped[s]) {
                    continue;
                }
                const double score = theta[s] * static_cast<double>(cs.obs[j].weight) * lengthFactor[s];
                if (score <= 0.0) {
                    continue;
                }
                denom += score;
                scores.emplace_back(cs.speciesList[s], score);
            }
            TaxID classification = 0;
            double sum = 0.0;
            if (!resolvePosterior(scores, denom, cumulativeThreshold, taxonomy, selected, classification, sum)) {
                continue;
            }
            qa.classification[q] = classification;
            qa.score[q] = static_cast<float>(sum);
            qa.selectedCount[q] = static_cast<uint32_t>(selected.size());
            std::copy(selected.begin(), selected.end(), qa.selected.begin() + begin);
        }
    }
}

// The read's own Metabuli idScore: that of its best candidate, which is what
// classify-candidates reports for a read with one top species (tied tops report
// their mean, at most this). 0 for a read without candidates.
float ownIdScore(const CandidateDBEntry &entry) {
    float best = 0.0f;
    for (const SpeciesCandidate &candidate : entry.candidates) {
        best = std::max(best, candidate.idScore);
    }
    return best;
}

// Fills one read's output row from its query's assignment. The taxon and score
// are the query's; the E-value and match counts stay the read's own, restricted
// to the selected species, as in the per-read path. A read without a candidate
// for the top species keeps E-value -1.
void fillGroupedRead(
    const CandidateDBEntry &entry,
    uint32_t q,
    const CandidateSet &cs,
    const QueryAssignments &qa,
    Query &query)
{
    unclassifiedRead(entry, query);

    const TaxID classification = qa.classification[q];
    if (classification == 0) {
        return;
    }
    query.classification = classification;
    query.idScore = qa.score[q];

    const TaxID *selectedBegin = qa.selected.data() + cs.queryOffsets[q];
    const TaxID *selectedEnd = selectedBegin + qa.selectedCount[q];
    for (const SpeciesCandidate &candidate : entry.candidates) {
        if (std::find(selectedBegin, selectedEnd, candidate.speciesId) == selectedEnd) {
            continue;
        }
        if (candidate.speciesId == *selectedBegin) {
            query.eValue = static_cast<float>(std::exp(static_cast<double>(candidate.logE)));
        }
        for (const auto &taxCount : candidate.taxCnt) {
            query.taxCnt[taxCount.first] += static_cast<int>(taxCount.second);
        }
    }
}

// ---------------------------------------------------------------------------
// Species filter
// ---------------------------------------------------------------------------

constexpr uint32_t NO_INDEX = UINT32_MAX;

struct SpeciesFilter {
    std::vector<uint32_t> queryReads;    // EM query -> reads labelled from it
    std::vector<Observation> ownObs;     // own units, CSR over ownOffsets
    std::vector<uint32_t> ownOffsets;

    std::vector<char> dropped;           // species index -> removed
    std::vector<uint64_t> topReads;      // species index -> reads it tops

    size_t ownCount() const {
        return ownOffsets.empty() ? 0 : ownOffsets.size() - 1;
    }
};

void prepareSpeciesFilter(
    CandidateDBReader &reader,
    size_t entryCount,
    const LocalParameters &par,
    const CandidateSet &cs,
    const GroupedQueries *gq,
    SpeciesFilter &filter)
{
    const size_t queryCnt = cs.queryCount();
    filter.queryReads.assign(queryCnt, 0);
    filter.ownOffsets.assign(1, 0);
    if (gq == nullptr) {
        for (size_t q = 0; q < queryCnt; ++q) {
            filter.queryReads[q] = cs.queryOffsets[q + 1] > cs.queryOffsets[q] ? 1 : 0;
        }
        return;
    }

    const ScoreModel model(par);
    CandidateDBEntry entry;
    for (size_t i = 0; i < entryCount; ++i) {
        const uint32_t q = gq->readQuery[i];
        if (q >= gq->groupCount) {
            filter.queryReads[q] = cs.queryOffsets[q + 1] > cs.queryOffsets[q] ? 1 : 0;
            continue;
        }
        if (!reader.getByIndex(i, entry, 0)) {
            continue;
        }
        if (ownIdScore(entry) <= par.groupMaxIdScore) {
            filter.queryReads[q] += 1;
            continue;
        }
        double best = 0.0;
        for (const SpeciesCandidate &candidate : entry.candidates) {
            best = std::max(best, model.score(candidate.idScore, entry.queryLength));
        }
        for (const SpeciesCandidate &candidate : entry.candidates) {
            Observation observation;
            observation.spIdx = cs.sp2idx.at(candidate.speciesId);
            observation.weight = static_cast<float>(
                model.weight(model.score(candidate.idScore, entry.queryLength), best));
            filter.ownObs.push_back(observation);
        }
        filter.ownOffsets.push_back(static_cast<uint32_t>(filter.ownObs.size()));
    }
}

// The top species of obs[begin, end) among the surviving ones: highest
// theta * weight * length factor, ties to the smaller taxon id as in resolvePosterior.
uint32_t topSpecies(
    const std::vector<Observation> &obs,
    uint32_t begin,
    uint32_t end,
    const CandidateSet &cs,
    const std::vector<double> &theta,
    const std::vector<double> &lengthFactor,
    const std::vector<char> &dropped)
{
    uint32_t top = NO_INDEX;
    double topScore = 0.0;
    for (uint32_t j = begin; j < end; ++j) {
        const uint32_t s = obs[j].spIdx;
        if (dropped[s]) {
            continue;
        }
        const double score = theta[s] * static_cast<double>(obs[j].weight) * lengthFactor[s];
        if (score <= 0.0) {
            continue;
        }
        if (top == NO_INDEX || score > topScore
            || (score == topScore && cs.speciesList[s] < cs.speciesList[top])) {
            top = s;
            topScore = score;
        }
    }
    return top;
}

// The top species of every EM query (queryTop) and own unit (ownTop) among the species not
// in removed, and the reads each species tops. Returns the reads with a top species.
uint64_t findTops(
    const CandidateSet &cs,
    const std::vector<double> &theta,
    const std::vector<double> &lengthFactor,
    const SpeciesFilter &filter,
    const std::vector<char> &removed,
    std::vector<uint32_t> &queryTop,
    std::vector<uint32_t> &ownTop,
    std::vector<uint64_t> &topReads)
{
    const size_t queryCnt = cs.queryCount();
    const size_t ownCnt = filter.ownCount();
    queryTop.assign(queryCnt, NO_INDEX);
    ownTop.assign(ownCnt, NO_INDEX);
    topReads.assign(cs.speciesList.size(), 0);
#ifdef OPENMP
#pragma omp parallel for schedule(dynamic, 1024)
#endif
    for (size_t q = 0; q < queryCnt; ++q) {
        queryTop[q] = filter.queryReads[q] == 0
                          ? NO_INDEX
                          : topSpecies(cs.obs, cs.queryOffsets[q], cs.queryOffsets[q + 1],
                                       cs, theta, lengthFactor, removed);
    }
#ifdef OPENMP
#pragma omp parallel for schedule(dynamic, 1024)
#endif
    for (size_t u = 0; u < ownCnt; ++u) {
        ownTop[u] = topSpecies(filter.ownObs, filter.ownOffsets[u], filter.ownOffsets[u + 1],
                               cs, theta, lengthFactor, removed);
    }

    uint64_t topped = 0;
    for (size_t q = 0; q < queryCnt; ++q) {
        if (queryTop[q] != NO_INDEX) {
            topReads[queryTop[q]] += filter.queryReads[q];
            topped += filter.queryReads[q];
        }
    }
    for (size_t u = 0; u < ownCnt; ++u) {
        if (ownTop[u] != NO_INDEX) {
            topReads[ownTop[u]] += 1;
            ++topped;
        }
    }
    return topped;
}

// One row per read group: what the EM saw as the group's query (its pooled
// candidate scores) and what it decided.
void writeGroupTable(
    const std::string &fileName,
    const CandidateSet &cs,
    const GroupedQueries &gq,
    const QueryAssignments &qa,
    TaxonomyWrapper *taxonomy)
{
    std::ofstream out(fileName);
    if (!out.is_open()) {
        std::cerr << "Error: could not open " << fileName << " for writing." << std::endl;
        return;
    }
    out << "#group_id\tn_reads\tn_reads_with_candidates\ttaxID\tscore\trank\tspeciesId:mean_idScore\n";

    std::vector<std::pair<float, TaxID>> ranked;
    for (uint32_t g = 0; g < gq.groupCount; ++g) {
        out << gq.groupIds[g] << '\t' << gq.queryReads[g] << '\t' << gq.groupReadsWithCand[g] << '\t';
        const TaxID classification = qa.classification[g];
        if (classification != 0) {
            const TaxonNode *node = taxonomy->taxonNode(classification);
            out << taxonomy->getOriginalTaxID(classification) << '\t' << qa.score[g] << '\t'
                << taxonomy->getString(node->rankIdx);
        } else {
            out << "0\t0\t-";
        }
        out << '\t';

        ranked.clear();
        for (uint32_t j = cs.queryOffsets[g]; j < cs.queryOffsets[g + 1]; ++j) {
            ranked.emplace_back(gq.obsMeanScore[j], cs.speciesList[cs.obs[j].spIdx]);
        }
        std::sort(ranked.begin(), ranked.end(),
                  [](const std::pair<float, TaxID> &a, const std::pair<float, TaxID> &b) {
                      if (a.first != b.first) {
                          return a.first > b.first;
                      }
                      return a.second < b.second;
                  });
        // Formatted by hand so the fixed precision does not leak into the stream
        // state used by the other columns.
        char token[64];
        for (const auto &species : ranked) {
            std::snprintf(token, sizeof(token), "%d:%.4f ",
                          static_cast<int>(taxonomy->getOriginalTaxID(species.second)),
                          static_cast<double>(species.first));
            out << token;
        }
        out << '\n';
    }
    out.close();
}

} // namespace

// em
//
//   metabuli em <candidate DB> <DB dir> <output directory> <job ID> [options]
//
// Outputs (<out> = <output directory>/<job ID>, matching classify-candidates):
//   <out>_classifications.tsv  per-read reclassification, same columns as classify-candidates
//   <out>_report.tsv           taxonomy report over those reclassified reads
//   <out>_EM_report.tsv        taxonomy report over the EM read mass of each species
//   <out>_abundance.tsv        per-species EM abundance (read mass share, without the
//                              --prior-mass pseudocount), read mass, reads it tops, whether
//                              the filter removed it (Dropped), reads it tops / read
//                              mass, and breadth; a species the filter removed shows the read
//                              mass, top reads and breadth it had when removed
//   <out>_groups.tsv           (--read-groupings 1) per-group pooled scores and assignment

// The groups live in <output directory>/grouping (groupMap, groups): em builds them there
// by grouping the reads of --query-file against --common-kmer-db, or, without those two
// flags, reuses what is already there (an earlier run, or a `metabuli grouping` result
// copied in).
int emAlgorithm(int argc, const char **argv, const Command &command) {
    LocalParameters &par = LocalParameters::getLocalInstance();
    // The built-in grouping shares the `grouping` command's defaults; flags still win.
    setGroupGenerationDefaults(par);
    par.parseParameters(argc, argv, command, true, Parameters::PARSE_ALLOW_EMPTY, 0);

    const std::string candidateDb = par.filenames[0];
    const std::string dbDir = par.filenames[1];
    const std::string outDir = par.filenames[2];
    const std::string jobId = par.filenames[3];

    // --- Validate inputs ---
    if (!FileUtil::fileExists(candidateDb.c_str())) {
        std::cerr << "Error: candidate DB " << candidateDb << " is not found." << std::endl;
        return 1;
    }
    if (!FileUtil::fileExists((candidateDb + ".index").c_str())) {
        std::cerr << "Error: candidate DB index " << candidateDb << ".index is not found." << std::endl;
        return 1;
    }
    if (!FileUtil::directoryExists(dbDir.c_str())) {
        std::cerr << "Error: database directory " << dbDir << " is not found." << std::endl;
        return 1;
    }

    // --- Validate the EM knobs before doing any work ---
    if (par.lcaPosterior <= 0.0 || par.lcaPosterior > 1.0) {
        std::cerr << "Error: --lca-posterior must be in (0.0, 1.0]." << std::endl;
        return 1;
    }

    // --- Read grouping inputs ---
    // The groups live in <output directory>/grouping:
    //   --query-file <R1[,R2]> --common-kmer-db <db>   group the reads here, (re)writing that directory
    //   neither                                        reuse the groupMap/groups already there
    const bool useGroups = par.readGroupings != 0;
    const std::string groupingDir = outDir + "/grouping";
    const std::string groupMapFileName = groupingDir + "/groupMap";
    const std::string groupsFileName = groupingDir + "/groups";
    std::vector<std::string> groupingReadFiles;
    bool groupHere = false;
    if (useGroups) {
        if (!par.queryFile.empty() || !par.commonKmerDb.empty()) {
            if (par.queryFile.empty() || par.commonKmerDb.empty()) {
                std::cerr << "Error: grouping the reads needs both --query-file <R1[,R2]> and --common-kmer-db <dir>."
                          << std::endl;
                return 1;
            }
            groupingReadFiles = Util::split(par.queryFile, ",");
            if (groupingReadFiles.empty() || groupingReadFiles.size() > 2) {
                std::cerr << "Error: --query-file takes one read file, or two comma-separated files for paired-end."
                          << std::endl;
                return 1;
            }
            for (const std::string &readFile : groupingReadFiles) {
                if (!FileUtil::fileExists(readFile.c_str())) {
                    std::cerr << "Error: read file " << readFile << " (from --query-file) is not found." << std::endl;
                    return 1;
                }
            }
            // Two files = paired-end, one file = single-end.
            par.seqMode = (groupingReadFiles.size() == 2) ? 2 : 1;
            std::string error;
            if (!prepareGroupGeneration(par, par.commonKmerDb, error, true)) {
                std::cerr << "Error: " << error << std::endl;
                return 1;
            }
            groupHere = true;
        } else if (!FileUtil::fileExists(groupMapFileName.c_str())) {
            std::cerr << "Error: --read-groupings 1 needs the read groups in " << groupingDir << ". Either" << std::endl;
            std::cerr << "         pass --query-file <R1[,R2]> --common-kmer-db <dir> to group the reads now, or" << std::endl;
            std::cerr << "         put the groupMap and groups of a `metabuli grouping` run there." << std::endl;
            return 1;
        }
    }

    if (!FileUtil::directoryExists(outDir.c_str())) {
        FileUtil::makeDir(outDir.c_str());
    }

    const int threadCount = par.threads <= 0 ? 1 : par.threads;
#ifdef OPENMP
    omp_set_num_threads(threadCount);
#endif

    if (groupHere) {
        std::cout << "Grouping reads        : " << par.queryFile << std::endl;
        std::cout << "Common k-mer DB       : " << par.commonKmerDb << std::endl;
        std::cout << "Grouping output       : " << groupingDir << std::endl;
        std::cout << "Grouping k-mers       : syncmer " << par.syncmer << ", s-mer length " << par.smerLen
                  << " (from the DB's kmer_params)" << std::endl;
        std::cout << "==================== read grouping ====================" << std::endl;
        const time_t groupingStart = time(nullptr);
        if (!runReadGrouping(par, groupingReadFiles, par.commonKmerDb, groupingDir)) {
            std::cerr << "Error: read grouping did not produce " << groupMapFileName << "." << std::endl;
            return 1;
        }
        std::cout << "==================== read grouping done (" << double(time(nullptr) - groupingStart)
                  << " s) ====================" << std::endl;
    } else if (useGroups) {
        std::cout << "Read groups reused    : " << groupingDir
                  << " (pass --query-file and --common-kmer-db to group again)" << std::endl;
    }

    TaxonomyWrapper *taxonomy = loadTaxonomy(dbDir, "");
    if (taxonomy == nullptr) {
        std::cerr << "Error: could not load the taxonomy from " << dbDir << "." << std::endl;
        return 1;
    }

    CandidateDBReader reader(candidateDb, threadCount);
    if (!reader.open(DBReader<unsigned int>::SORT_BY_ID)) {
        std::cerr << "Error: failed to open candidate DB " << candidateDb << std::endl;
        delete taxonomy;
        return 1;
    }
    const size_t entryCount = reader.size();

    std::cout << "Candidate DB          : " << candidateDb << std::endl;
    std::cout << "Candidate DB entries  : " << entryCount << std::endl;
    if (par.emScoreMode == 0) {
        std::cout << "Score weight          : idScore^p, p = " << par.scorePower << std::endl;
    } else {
        std::cout << "Score weight          : exp(lambda * (S - S_best)), S = idScore * read length, lambda = "
                  << par.emLambda << std::endl;
    }
    std::cout << "Uniform prior (phi)   : " << par.priorMass << std::endl;
    std::cout << "Abundance exponent    : " << ABUNDANCE_EXPONENT << std::endl;
    std::cout << "SQUAREM               : on (step clamped to ["
              << SQUAREM_STEP_MIN << ", " << SQUAREM_STEP_MAX << "])" << std::endl;
    std::cout << "Read grouping         : " << (useGroups ? "on" : "off") << std::endl;
    if (useGroups) {
        std::cout << "Group label applies to: grouped reads with idScore <= " << par.groupMaxIdScore << std::endl;
        std::cout << "Group weight          : "
                  << (par.groupWeight != 0 ? "read count of the group" : "1 per group") << std::endl;
    }
    std::cout << "--------------------" << std::endl;

    // --- Pass 1: candidate DB (+ read groups) -> EM observations ---
    CandidateSet cs;
    GroupedQueries gq;
    if (useGroups) {
        ReadGrouping grouping;
        if (!loadGroupMap(groupMapFileName, entryCount, grouping)
            || !checkGroupsFile(groupsFileName, entryCount, grouping)) {
            reader.close();
            delete taxonomy;
            return 1;
        }
        std::cout << "Read groups           : " << grouping.groupCount << std::endl;
        std::cout << "Reads in a group      : " << grouping.groupedReads << "/" << entryCount << std::endl;
        if (!loadGroupedObservations(reader, entryCount, par, grouping, cs, gq)) {
            std::cout << "No species candidates found in " << candidateDb << ". Nothing to do." << std::endl;
            reader.close();
            delete taxonomy;
            return 1;
        }
        std::cout << "Group size            : mean "
                  << (gq.groupCount > 0
                          ? static_cast<double>(grouping.groupedReads) / static_cast<double>(gq.groupCount)
                          : 0.0)
                  << ", max " << gq.maxGroupReads << std::endl;
        std::cout << "Reads with candidates : " << cs.readsWithCandidates << "/" << entryCount << std::endl;
        std::cout << "EM queries            : " << cs.queryCount() << " (" << gq.groupCount << " groups + "
                  << (cs.queryCount() - gq.groupCount) << " single reads), "
                  << cs.queriesWithCandidates << " with candidates" << std::endl;
        // Always a whole number: every query mass is a read count (or 1).
        std::cout << "Read mass (R)         : " << static_cast<unsigned long long>(cs.totalMass) << std::endl;
    } else {
        if (!loadObservations(reader, entryCount, par, cs)) {
            std::cout << "No species candidates found in " << candidateDb << ". Nothing to do." << std::endl;
            reader.close();
            delete taxonomy;
            return 1;
        }
        std::cout << "Reads with candidates : " << cs.readsWithCandidates << "/" << entryCount << std::endl;
    }
    std::cout << "Distinct species      : " << cs.speciesList.size() << std::endl;
    std::cout << "Observations          : " << cs.obs.size() << std::endl;

    // --- Length factor ---
    const std::vector<double> lengthFactorByIdx = buildLengthFactors(dbDir, cs);
    // --- EM ---
    std::cout << "--------------------" << std::endl;
    std::cout << "Running EM ..." << std::endl;
    std::vector<double> theta = runEm(cs, lengthFactorByIdx, par);
    printAbundanceDistribution(theta);
    std::vector<double> readMass = readMassOf(cs, theta, lengthFactorByIdx);
    SpeciesFilter filter;
    prepareSpeciesFilter(reader, entryCount, par, cs, useGroups ? &gq : nullptr, filter);

    // --- Breadth ---
    std::cout << "--------------------" << std::endl;
    std::cout << "Computing breadth ..." << std::endl;
    // species2genomeSize.tsv of the DB dir and of each kmer-lists/<name>/ (sub-db layout).
    const std::unordered_map<TaxID, uint64_t> sp2genomeSize = loadSpeciesGenomeSizes(dbDir);
    Breadth breadth = breadthOf(reader, entryCount, cs, useGroups ? &gq : nullptr, theta,
                                lengthFactorByIdx, sp2genomeSize);
    if (!breadth.anyPosition) {
        std::cout << "No k-mer positions in the candidate DB (a DB built with --kmer-pos 1 has them); "
                  << "breadth is NA" << (par.filterBreadthRatio > 0.0 ? " and filters nothing" : "")
                  << "." << std::endl;
    } else {
        std::cout << "Genome sizes          : " << sp2genomeSize.size() << " species (" << dbDir
                  << ", and its " << SUBDB_DIR_NAME << "/*)" << std::endl;
    }

    // --- Species filter: remove the species failing a rule, refit the EM, repeat ---
    // A removed species' row in _abundance.tsv shows what it had when it was removed.
    const size_t speciesCnt = cs.speciesList.size();
    std::vector<char> removed(speciesCnt, 0);
    std::vector<double> shownMass(speciesCnt, 0.0);
    std::vector<uint64_t> shownTop(speciesCnt, 0);
    std::vector<double> shownBreadth(speciesCnt, NO_BREADTH);
    std::vector<double> shownExpected(speciesCnt, NO_BREADTH);
    std::vector<double> shownBreadthRatio(speciesCnt, NO_BREADTH);
    const bool filterOn = par.filterTopRatio > 0.0 || par.filterBreadthRatio > 0.0;
    if (filterOn) {
        std::cout << "--------------------" << std::endl;
        std::cout << "Filtering species (top reads / read mass >= " << par.filterTopRatio
                  << ", breadth / expected breadth >= " << par.filterBreadthRatio
                  << "), refitting the EM after each round ..." << std::endl;
        std::vector<uint32_t> queryTop;
        std::vector<uint32_t> ownTop;
        std::vector<uint64_t> topReads;
        size_t removedTotal = 0;
        for (int round = 1;; ++round) {
            findTops(cs, theta, lengthFactorByIdx, filter, removed, queryTop, ownTop, topReads);
            size_t newly = 0, byRatio = 0, byBreadth = 0;
            for (size_t s = 0; s < speciesCnt; ++s) {
                if (removed[s]) {
                    continue;
                }
                const double topRatio = readMass[s] > 0.0 ? static_cast<double>(topReads[s]) / readMass[s] : 0.0;
                const bool failRatio = topRatio < par.filterTopRatio;
                const bool failBreadth = breadth.ratio[s] != NO_BREADTH && breadth.ratio[s] < par.filterBreadthRatio;
                if (!failRatio && !failBreadth) {
                    continue;
                }
                removed[s] = 1;
                shownMass[s] = readMass[s];
                shownTop[s] = topReads[s];
                shownBreadth[s] = breadth.value[s];
                shownExpected[s] = breadth.expected[s];
                shownBreadthRatio[s] = breadth.ratio[s];
                ++newly;
                byRatio += failRatio;
                byBreadth += failBreadth;
            }
            removedTotal += newly;
            std::cout << "  round " << round << ": " << newly << " species removed (top reads / read mass "
                      << byRatio << ", breadth ratio " << byBreadth << "), " << (speciesCnt - removedTotal) << " left"
                      << std::endl;
            if (newly == 0) {
                break;
            }
            std::cout << "Refitting EM ..." << std::endl;
            theta = runEm(cs, lengthFactorByIdx, par, &removed, &theta);
            readMass = readMassOf(cs, theta, lengthFactorByIdx);
            breadth = breadthOf(reader, entryCount, cs, useGroups ? &gq : nullptr, theta,
                                lengthFactorByIdx, sp2genomeSize);
        }
        std::cout << "Filter removed        : " << removedTotal << "/" << speciesCnt << " species" << std::endl;
        printAbundanceDistribution(theta);
    }

    // Abundance without the uniform prior, for _abundance.tsv and _EM_report.tsv: each
    // surviving species' read mass over the read mass of all of them.
    std::vector<double> abundance(speciesCnt, 0.0);
    {
        double keptMass = 0.0;
        for (size_t s = 0; s < speciesCnt; ++s) {
            if (!removed[s]) {
                keptMass += readMass[s];
            }
        }
        for (size_t s = 0; s < speciesCnt; ++s) {
            if (!removed[s] && keptMass > 0.0) {
                abundance[s] = readMass[s] / keptMass;
            }
        }
    }

    // The reads each surviving species tops, for _abundance.tsv.
    filter.dropped = removed;
    {
        std::vector<uint32_t> queryTop;
        std::vector<uint32_t> ownTop;
        findTops(cs, theta, lengthFactorByIdx, filter, removed, queryTop, ownTop, filter.topReads);
    }

    // Species-keyed views for the per-read pass: the surviving species only.
    std::unordered_map<TaxID, double> thetaBySp;
    std::unordered_map<TaxID, double> lengthFactorBySp;
    thetaBySp.reserve(cs.speciesList.size());
    lengthFactorBySp.reserve(cs.speciesList.size());
    for (size_t i = 0; i < cs.speciesList.size(); ++i) {
        if (filter.dropped[i]) {
            continue;
        }
        thetaBySp[cs.speciesList[i]] = theta[i];
        lengthFactorBySp[cs.speciesList[i]] = lengthFactorByIdx[i];
    }

    // --- Output wiring ---
    const std::string outPrefix = outDir + "/" + jobId;
    const std::string classificationFileName = outPrefix + "_classifications.tsv";
    const std::string reportFileName = outPrefix + "_report.tsv";
    const std::string emReportFileName = outPrefix + "_EM_report.tsv";
    const std::string abundanceFileName = outPrefix + "_abundance.tsv";
    const std::string groupFileName = outPrefix + "_groups.tsv";

    Reporter reporter(par, taxonomy, reportFileName);
    reporter.setReadClassificationFileName(classificationFileName);
    // Only ReportType::EM is emitted here; the reclassified-read report is the
    // ReportType::Default one above, so both EM slots can share a name.
    reporter.setEmReportFileNames(emReportFileName, emReportFileName);

    // --- Pass 2 (grouped): classify every EM query once ---
    QueryAssignments qa;
    if (useGroups) {
        std::cout << "--------------------" << std::endl;
        std::cout << "Classifying read groups ..." << std::endl;
        assignQueries(cs, theta, lengthFactorByIdx, filter.dropped, par.lcaPosterior, taxonomy, qa);
        size_t classifiedGroups = 0;
        for (uint32_t g = 0; g < gq.groupCount; ++g) {
            classifiedGroups += (qa.classification[g] != 0);
        }
        std::cout << "Groups classified     : " << classifiedGroups << "/" << gq.groupCount << std::endl;
        writeGroupTable(groupFileName, cs, gq, qa, taxonomy);
    }

    // --- Pass 3: reclassify every read and write the classification file ---
    std::cout << "--------------------" << std::endl;
    std::cout << "Reclassifying reads ..." << std::endl;
    reporter.openReadClassificationFile();

    std::unordered_map<TaxID, unsigned int> reclassifiedTaxCounts;
    std::unordered_map<TaxID, double> cladeScoreSums;
    size_t reclassifiedCnt = 0;
    size_t unreadableCnt = 0;
    size_t groupLabelledCnt = 0;   // grouped reads that took their group's assignment
    size_t groupKeptOwnCnt = 0;    // grouped reads above --group-max-idscore, classified on their own

    const ScoreModel scoreModel(par);
    std::vector<Query> chunk;
    for (size_t chunkStart = 0; chunkStart < entryCount; chunkStart += OUTPUT_CHUNK) {
        const size_t chunkEnd = std::min(entryCount, chunkStart + OUTPUT_CHUNK);
        chunk.assign(chunkEnd - chunkStart, Query());

#ifdef OPENMP
#pragma omp parallel shared(reader, chunk, chunkStart, chunkEnd, thetaBySp, lengthFactorBySp, \
        taxonomy, par, scoreModel, useGroups, cs, gq, qa, filter) \
        reduction(+:groupLabelledCnt, groupKeptOwnCnt)
#endif
        {
            int threadIdx = 0;
#ifdef OPENMP
            threadIdx = omp_get_thread_num();
#endif
            CandidateDBEntry entry;
            std::vector<std::pair<TaxID, double>> scratchScores;
            std::vector<TaxID> scratchSpecies;
#ifdef OPENMP
#pragma omp for schedule(dynamic, 256)
#endif
            for (size_t i = chunkStart; i < chunkEnd; ++i) {
                if (!reader.getByIndex(i, entry, threadIdx)) {
                    continue;
                }
                // A grouped read with a confident classification of its own keeps it; only the
                // reads at or below --group-max-idscore are relabelled from their group. The
                // single-read queries of ungrouped reads are their per-read result already.
                const bool inGroup = useGroups && gq.readQuery[i] < gq.groupCount;
                const bool takeGroup = inGroup && ownIdScore(entry) <= par.groupMaxIdScore;
                if (inGroup) {
                    if (takeGroup) {
                        ++groupLabelledCnt;
                    } else {
                        ++groupKeptOwnCnt;
                    }
                }
                const uint32_t q = useGroups ? gq.readQuery[i] : static_cast<uint32_t>(i);
                Query &query = chunk[i - chunkStart];
                if (useGroups && (!inGroup || takeGroup)) {
                    fillGroupedRead(entry, q, cs, qa, query);
                } else {
                    reclassifyRead(entry, thetaBySp, lengthFactorBySp,
                                   par.lcaPosterior, scoreModel, taxonomy,
                                   query, scratchScores, scratchSpecies);
                }
            }
        }

        // writeReadClassification stops at the first entry with an empty name, so
        // drop unreadable entries instead of letting one truncate the chunk.
        const size_t beforeCompaction = chunk.size();
        chunk.erase(std::remove_if(chunk.begin(), chunk.end(),
                                   [](const Query &query) { return query.name.empty(); }),
                    chunk.end());
        unreadableCnt += beforeCompaction - chunk.size();

        for (const Query &query : chunk) {
            if (query.classification != 0) {
                reclassifiedTaxCounts[query.classification] += 1;
                addScoreToClade(taxonomy, query.classification, query.idScore, cladeScoreSums);
                ++reclassifiedCnt;
            }
        }
        reporter.writeReadClassification(chunk);
    }
    reporter.closeReadClassificationFile();
    std::cout << "Reads reclassified    : " << reclassifiedCnt << "/" << entryCount << std::endl;
    if (useGroups) {
        std::cout << "Grouped reads         : " << groupLabelledCnt << " took their group's assignment (idScore <= "
                  << par.groupMaxIdScore << "), " << groupKeptOwnCnt << " kept their own" << std::endl;
    }
    if (unreadableCnt > 0) {
        std::cout << "Warning: " << unreadableCnt
                  << " candidate DB entries could not be read and are absent from the output." << std::endl;
    }

    // --- Report over the reclassified reads (classify-candidates format) ---
    const std::unordered_map<TaxID, std::vector<TaxID>> parentToChildren = taxonomy->getParentToChildren();
    std::unordered_map<TaxID, TaxonCounts> reclassifiedCladeCounts =
        taxonomy->getCladeCounts(reclassifiedTaxCounts, parentToChildren);
    std::unordered_map<TaxID, double> avgScores;
    addAverageScoresToMap(cladeScoreSums, reclassifiedCladeCounts, avgScores);
    reporter.writeReportFile(static_cast<int>(entryCount), reclassifiedCladeCounts,
                             avgScores, ReportType::Default);

    // --- Report over the raw EM abundances ---
    // Each surviving species counts its read mass (rounded), without the uniform prior
    // theta carries; the reads left over are reported as unclassified.
    std::unordered_map<TaxID, unsigned int> emTaxCounts;
    unsigned long long explained = 0;
    for (size_t i = 0; i < cs.speciesList.size(); ++i) {
        if (removed[i]) {
            continue;
        }
        const unsigned int count = static_cast<unsigned int>(std::llround(readMass[i]));
        if (count == 0) {
            continue;
        }
        emTaxCounts[cs.speciesList[i]] = count;
        explained += count;
    }
    if (static_cast<unsigned long long>(entryCount) > explained) {
        emTaxCounts[0] = static_cast<unsigned int>(entryCount - explained);
    }
    std::unordered_map<TaxID, TaxonCounts> emCladeCounts =
        taxonomy->getCladeCounts(emTaxCounts, parentToChildren);
    reporter.writeReportFile(static_cast<int>(entryCount), emCladeCounts, ReportType::EM);

    // --- Per-species abundance table ---
    {
        std::vector<size_t> order(cs.speciesList.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&abundance, &cs](size_t a, size_t b) {
            if (abundance[a] != abundance[b]) {
                return abundance[a] > abundance[b];
            }
            return cs.speciesList[a] < cs.speciesList[b];
        });

        std::ofstream abundanceFile(abundanceFileName);
        if (!abundanceFile.is_open()) {
            std::cerr << "Error: could not open " << abundanceFileName << " for writing." << std::endl;
        } else {
            abundanceFile << "#speciesId\tabundance\tread_mass\ttop_mapped_reads#\tDropped\ttop_mass_ratio"
                          << "\tbreadth\texpected_breadth\tbreadth_ratio\n";
            for (const size_t i : order) {
                const double mass = removed[i] ? shownMass[i] : readMass[i];
                const uint64_t top = removed[i] ? shownTop[i] : filter.topReads[i];
                const double breadthCols[3] = {
                    removed[i] ? shownBreadth[i] : breadth.value[i],
                    removed[i] ? shownExpected[i] : breadth.expected[i],
                    removed[i] ? shownBreadthRatio[i] : breadth.ratio[i]};
                abundanceFile << taxonomy->getOriginalTaxID(cs.speciesList[i]) << '\t'
                              << abundance[i] << '\t'
                              << mass << '\t'
                              << top << '\t'
                              << static_cast<int>(filter.dropped[i]) << '\t'
                              << (mass > 0.0 ? static_cast<double>(top) / mass : 0.0);
                for (const double value : breadthCols) {
                    abundanceFile << '\t';
                    if (value == NO_BREADTH) {
                        abundanceFile << "NA";
                    } else {
                        abundanceFile << value;
                    }
                }
                abundanceFile << '\n';
            }
            abundanceFile.close();
        }

        std::cout << "--------------------" << std::endl;
        std::cout << "speciesId\tabundance" << std::endl;
        for (size_t r = 0; r < order.size() && r < MAX_REPORT_ROWS; ++r) {
            const size_t i = order[r];
            std::cout << taxonomy->getOriginalTaxID(cs.speciesList[i]) << '\t'
                      << abundance[i] << std::endl;
        }
        if (order.size() > MAX_REPORT_ROWS) {
            std::cout << "... (" << (order.size() - MAX_REPORT_ROWS) << " more species)" << std::endl;
        }
    }

    reader.close();
    delete taxonomy;

    std::cout << "--------------------" << std::endl;
    std::cout << "Reclassification      : " << classificationFileName << std::endl;
    std::cout << "Report                : " << reportFileName << std::endl;
    std::cout << "EM abundance report   : " << emReportFileName << std::endl;
    std::cout << "EM abundance table    : " << abundanceFileName << std::endl;
    if (useGroups) {
        std::cout << "Read group table      : " << groupFileName << std::endl;
    }
    std::cout << "EM completed." << std::endl;
    return 0;
}
