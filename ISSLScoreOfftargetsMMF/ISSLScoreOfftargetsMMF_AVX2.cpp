#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <immintrin.h>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include "ISSLScoreOfftargetsMMF.hpp"

using std::string;
using std::vector;
using namespace boost::iostreams;

constexpr size_t SEQUENCE_LENGTH = 20;

// The reference's scoring and early-stop semantics are retained. A threshold
// of zero disables early stopping so complete scores can also be requested.
otScoreMethod scoreMethod;
bool calcCfd = false;
bool calcMit = false;
double maximum_sum;

// Offsets refer to hydrated records, not to the original compressed index.
// The Dispatcher has already selected the buckets. Guides refer to these
// compact ranges by vector index; slice/bucket identities stay in Python.
struct SelectedBucket {
    uint64_t compactOffsetBytes;
    uint64_t numCandidates;
};

struct QueryResult {
    double mit = 100.0;
    double cfd = 100.0;
    bool stoppedEarly = false;
};

uint64_t sequenceToSignature(const string& sequence) {
    if (sequence.size() != SEQUENCE_LENGTH)
        throw std::runtime_error("Each query must contain exactly 20 bases");
    uint64_t signature = 0;
    for (size_t position = 0; position < SEQUENCE_LENGTH; ++position) {
        unsigned base;
        switch (sequence[position]) {
            case 'A': base = 0; break;
            case 'C': base = 1; break;
            case 'G': base = 2; break;
            case 'T': base = 3; break;
            default: throw std::runtime_error("Queries must contain only A/C/G/T");
        }
        signature |= uint64_t(base) << (position * 2);
    }
    return signature;
}

static uint64_t readLittleEndian(const uint8_t* data, unsigned bytes) {
    uint64_t value = 0;
    for (unsigned i = 0; i < bytes; ++i)
        value |= uint64_t(data[i]) << (8 * i);
    return value;
}

static uint64_t parseUnsigned(const string& token, const char* description) {
    if (token.empty() || token.find_first_not_of("0123456789") != string::npos)
        throw std::runtime_error(string("Invalid ") + description);
    size_t used = 0;
    const uint64_t value = std::stoull(token, &used);
    if (used != token.size())
        throw std::runtime_error(string("Invalid ") + description);
    return value;
}

static uint64_t readPlanNumber(std::istream& input) {
    string token;
    if (!(input >> token)) throw std::runtime_error("Truncated selected-bucket plan");
    return parseUnsigned(token, "selected-bucket plan number");
}

void accumulate_scores(double& totScoreMit, double& totScoreCfd, bool& checkNextOfftargets, uint64_t mismatches, uint64_t dist, uint64_t occurrences, uint64_t searchSignature, uint64_t offTargetSignature) {
    if (dist >= 0 && dist <= 4) {
        // Begin calculating MIT score
        if (calcMit) {
            if (dist > 0) {
                totScoreMit += precalculatedMITScores.at(mismatches) * (double)occurrences;
            }
        }

        // Begin calculating CFD score
        if (calcCfd) {
            /** "In other words, for the CFD score, a value of 0
                *      indicates no predicted off-target activity whereas
                *      a value of 1 indicates a perfect match"
                *      John Doench, 2016.
                *      https://www.nature.com/articles/nbt.3437
            */
            double cfdScore = 0;
            if (dist == 0) {
                cfdScore = 1;
            }
            else {
                cfdScore = cfdPamPenalties[0b1010]; // PAM: NGG, TODO: do not hard-code the PAM

                for (size_t pos = 0; pos < 20; pos++) {
                    size_t mask = pos << 4;

                    /** Create the mask to look up the position-identity score
                        *      In Python... c2b is char to bit
                        *       mask = pos << 4
                        *       mask |= c2b[sgRNA[pos]] << 2
                        *       mask |= c2b[revcom(offTaret[pos])]
                        *
                        *      Find identity at `pos` for search signature
                        *      example: find identity in pos=2
                        *       Recall ISSL is inverted, hence:
                        *                   3'-  T  G  C  C  G  A -5'
                        *       start           11 10 01 01 10 00
                        *       3UL << pos*2    00 00 00 11 00 00
                        *       and             00 00 00 01 00 00
                        *       shift           00 00 00 00 01 00
                        */
                    uint64_t searchSigIdentityPos = searchSignature;
                    searchSigIdentityPos &= (3ULL << (pos * 2));
                    searchSigIdentityPos = searchSigIdentityPos >> (pos * 2);
                    searchSigIdentityPos = searchSigIdentityPos << 2;

                    /** Find identity at `pos` for offtarget
                        *      Example: find identity in pos=2
                        *      Recall ISSL is inverted, hence:
                        *                  3'-  T  G  C  C  G  A -5'
                        *      start           11 10 01 01 10 00
                        *      3UL<<pos*2      00 00 00 11 00 00
                        *      and             00 00 00 01 00 00
                        *      shift           00 00 00 00 00 01
                        *      rev comp 3UL    00 00 00 00 00 10 (done below)
                        */
                    uint64_t offtargetIdentityPos = offTargetSignature;
                    offtargetIdentityPos &= (3ULL << (pos * 2));
                    offtargetIdentityPos = offtargetIdentityPos >> (pos * 2);

                    /** Complete the mask
                        *      reverse complement (^3UL) `offtargetIdentityPos` here
                        */
                    mask = (mask | searchSigIdentityPos | (offtargetIdentityPos ^ 3UL));

                    if (searchSigIdentityPos >> 2 != offtargetIdentityPos) {
                        cfdScore *= cfdPosPenalties[mask];
                    }
                }
            }
            totScoreCfd += cfdScore * (double)occurrences;
        }

        /** Stop calculating global score early if possible */
        if (scoreMethod == otScoreMethod::mitAndCfd) {
            if (totScoreMit > maximum_sum && totScoreCfd > maximum_sum) {
                checkNextOfftargets = false;
                return;
            }
        }
        if (scoreMethod == otScoreMethod::mitOrCfd) {
            if (totScoreMit > maximum_sum || totScoreCfd > maximum_sum) {
                checkNextOfftargets = false;
                return;
            }
        }
        if (scoreMethod == otScoreMethod::avgMitCfd) {
            if (((totScoreMit + totScoreCfd) / 2.0) > maximum_sum) {
                checkNextOfftargets = false;
                return;
            }
        }
        if (scoreMethod == otScoreMethod::mit) {
            if (totScoreMit > maximum_sum) {
                checkNextOfftargets = false;
                return;
            }
        }
        if (scoreMethod == otScoreMethod::cfd) {
            if (totScoreCfd > maximum_sum) {
                checkNextOfftargets = false;
                return;
            }
        }
    }
}


static vector<vector<SelectedBucket>> readSelectedBuckets(
    const string& planPath, size_t queryCount, uint64_t candidateFileSize,
    uint64_t recordBytes) {
    // Whitespace-separated plan, with no shard worker identity or key lookup:
    //   bucketCount
    //   compactOffsetBytes candidateCount  [bucketCount rows]
    //   queryCount
    //   selectedBucketCount bucketIndex...  [one row per query]
    // Python validates one selected bucket per index slice. The indexes here
    // preserve that slice traversal order. Empty selected buckets have zero
    // records. Bucket ranges cover candidates.bin exactly.
    std::ifstream plan(planPath);
    if (!plan) throw std::runtime_error("Cannot open selected-bucket plan");
    const uint64_t bucketCount = readPlanNumber(plan);
    if (queryCount != 0 && bucketCount == 0)
        throw std::runtime_error("Queries require selected bucket ranges");

    vector<SelectedBucket> selectedBuckets;
    uint64_t expectedOffset = 0;
    for (uint64_t i = 0; i < bucketCount; ++i) {
        const uint64_t offset = readPlanNumber(plan);
        const uint64_t count = readPlanNumber(plan);
        if (offset != expectedOffset || offset > candidateFileSize ||
            count > (candidateFileSize - offset) / recordBytes)
            throw std::runtime_error("Invalid candidate bucket range");
        selectedBuckets.push_back(SelectedBucket{offset, count});
        expectedOffset += count * recordBytes;
    }
    if (expectedOffset != candidateFileSize)
        throw std::runtime_error("Plan does not cover candidate file");
    if (readPlanNumber(plan) != queryCount)
        throw std::runtime_error("Plan/query count mismatch");

    vector<vector<SelectedBucket>> queryBuckets(queryCount);
    for (size_t query = 0; query < queryCount; ++query) {
        const uint64_t count = readPlanNumber(plan);
        if (count == 0 || count > selectedBuckets.size())
            throw std::runtime_error("Invalid query bucket count");
        std::set<uint64_t> queryIndexes;
        for (uint64_t bucket = 0; bucket < count; ++bucket) {
            const uint64_t index = readPlanNumber(plan);
            if (index >= selectedBuckets.size())
                throw std::runtime_error("Query references an absent bucket range");
            if (!queryIndexes.insert(index).second)
                throw std::runtime_error("Query selects the same bucket range twice");
            queryBuckets[query].push_back(selectedBuckets[index]);
        }
    }
    plan >> std::ws;
    if (plan.bad() || plan.peek() != std::char_traits<char>::eof())
        throw std::runtime_error("Unexpected trailing plan data");
    return queryBuckets;
}

static void readCandidate(const uint8_t*& candidate, unsigned idBits,
                          uint64_t& signature, uint64_t& globalId,
                          uint64_t& occurrences) {
    signature = readLittleEndian(candidate, 8);
    candidate += 8;
    globalId = readLittleEndian(candidate, idBits / 8);
    candidate += idBits / 8;
    occurrences = readLittleEndian(candidate, 4);
    candidate += 4;
    if (signature >> (SEQUENCE_LENGTH * 2))
        throw std::runtime_error("Candidate signature exceeds 20 bases");
}

using SeenOfftargets = phmap::flat_hash_map<uint64_t, std::pair<uint64_t, uint64_t>>;

static bool seenOfftargetAlready(SeenOfftargets& seen, uint64_t globalId,
                                uint64_t signature, uint64_t occurrences) {
    const auto inserted = seen.emplace(globalId, std::make_pair(signature, occurrences));
    if (inserted.second) return false;
    if (inserted.first->second.first != signature ||
        inserted.first->second.second != occurrences)
        throw std::runtime_error("Conflicting hydrated records for one global off-target ID");
    return true;
}

static int runMapper(int argc, char** argv) {
    if (argc != 8) {
        std::fprintf(stderr,
            "Usage: %s [candidates] [query file] [selected-bucket plan] "
            "[idBits] [max distance: 0..4] [score-threshold: 0..100] "
            "[score-method]\n", argv[0]);
        return 1;
    }
    const string candidatePath = argv[1];
    const string queryPath = argv[2];
    const string planPath = argv[3];
    const uint64_t parsedBits = parseUnsigned(argv[4], "global ID width");
    if (parsedBits != 32 && parsedBits != 64)
        throw std::runtime_error("Global ID width must be 32 or 64");
    const unsigned idBits = static_cast<unsigned>(parsedBits);
    const uint64_t maxDist = parseUnsigned(argv[5], "maximum distance");
    if (maxDist > 4)
        throw std::runtime_error("Maximum distance must be between zero and four");
    size_t thresholdEnd = 0;
    const double threshold = std::stod(argv[6], &thresholdEnd);
    if (thresholdEnd != string(argv[6]).size() || !std::isfinite(threshold) ||
        threshold < 0.0 || threshold > 100.0)
        throw std::runtime_error("Score threshold must be between zero and 100");
    maximum_sum = threshold == 0.0 ? std::numeric_limits<double>::infinity()
                                  : (10000.0 - threshold * 100.0) / threshold;

    const string method = argv[7];
    if (method == "and") scoreMethod = otScoreMethod::mitAndCfd;
    else if (method == "or") scoreMethod = otScoreMethod::mitOrCfd;
    else if (method == "avg") scoreMethod = otScoreMethod::avgMitCfd;
    else if (method == "mit") scoreMethod = otScoreMethod::mit;
    else if (method == "cfd") scoreMethod = otScoreMethod::cfd;
    else throw std::runtime_error("Scoring method must be and, or, avg, mit, or cfd");
    calcMit = method != "cfd";
    calcCfd = method != "mit";

    const uint64_t recordBytes = 12 + idBits / 8;
    const auto fileBytes = std::filesystem::file_size(candidatePath);
    if (fileBytes > std::numeric_limits<size_t>::max() || fileBytes % recordBytes)
        throw std::runtime_error("Invalid hydrated candidate file size");
    const uint64_t candidateFileSize = static_cast<uint64_t>(fileBytes);
    mapped_file_source candidateMapping;
    const uint8_t* candidates = nullptr;
    if (candidateFileSize != 0) {
        candidateMapping.open(candidatePath);
        if (!candidateMapping.is_open() || candidateMapping.size() != fileBytes)
            throw std::runtime_error("Cannot map complete candidate file");
        candidates = reinterpret_cast<const uint8_t*>(candidateMapping.data());
    }

    std::ifstream queryInput(queryPath);
    if (!queryInput) throw std::runtime_error("Cannot open query file");
    vector<string> querySequences;
    vector<uint64_t> querySignatures;
    string sequence;
    while (std::getline(queryInput, sequence)) {
        if (!sequence.empty() && sequence.back() == '\r') sequence.pop_back();
        querySignatures.push_back(sequenceToSignature(sequence));
        querySequences.push_back(sequence);
    }
    if (queryInput.bad()) throw std::runtime_error("Failed reading query file");
    if (querySignatures.size() > static_cast<size_t>(std::numeric_limits<std::ptrdiff_t>::max()))
        throw std::runtime_error("Too many queries for the parallel loop");
    const size_t queryCount = querySignatures.size();
    const auto queryBuckets = readSelectedBuckets(
        planPath, queryCount, candidateFileSize, recordBytes);
    vector<QueryResult> results(queryCount);
    vector<std::exception_ptr> queryErrors(queryCount);

    // Respect the existing OpenMP/environment configuration. The deduplication
    // set is per worker, cleared between guides, and contains selected IDs only:
    // no whole-genome-sized bitset and no cross-worker threshold updates.
    #pragma omp parallel
    {
        SeenOfftargets seenOfftargets;
        #pragma omp for
        for (std::ptrdiff_t searchIdx = 0;
             searchIdx < static_cast<std::ptrdiff_t>(queryCount); ++searchIdx) {
            try {
                seenOfftargets.clear();
                const uint64_t searchSignature = querySignatures[searchIdx];
                const __m256i searchSignatureVec =
                    _mm256_set1_epi64x(static_cast<int64_t>(searchSignature));
                double totScoreMit = 0.0, totScoreCfd = 0.0;
                bool checkNextOfftargets = true;
                for (const SelectedBucket& bucket : queryBuckets[searchIdx]) {
                    if (!checkNextOfftargets) break;
                    if (bucket.numCandidates == 0) continue;
                    const uint8_t* candidate = candidates + bucket.compactOffsetBytes;
                    alignas(32) uint64_t sigBuf[4], idBuf[4], occBuf[4];
                    uint64_t j = 0;
                    for (; bucket.numCandidates - j >= 4 && checkNextOfftargets; j += 4) {
                        for (int lane = 0; lane < 4; ++lane)
                            readCandidate(candidate, idBits, sigBuf[lane],
                                          idBuf[lane], occBuf[lane]);
                        const __m256i offTargetsVec =
                            _mm256_load_si256(reinterpret_cast<const __m256i*>(sigBuf));
                        const __m256i xored = _mm256_xor_si256(searchSignatureVec, offTargetsVec);
                        const __m256i evenBits = _mm256_and_si256(
                            xored, _mm256_set1_epi64x(0xAAAAAAAAAAAAAAAAULL));
                        const __m256i oddBits = _mm256_and_si256(
                            xored, _mm256_set1_epi64x(0x5555555555555555ULL));
                        const __m256i mismatchVec =
                            _mm256_or_si256(_mm256_srli_epi64(evenBits, 1), oddBits);
                        alignas(32) uint64_t mismatches[4];
                        _mm256_store_si256(reinterpret_cast<__m256i*>(mismatches), mismatchVec);
                        for (int lane = 0; lane < 4; ++lane) {
                            const uint64_t dist = popcount64(mismatches[lane]);
                            if (dist > maxDist || seenOfftargetAlready(
                                    seenOfftargets, idBuf[lane], sigBuf[lane], occBuf[lane]))
                                continue;
                            accumulate_scores(totScoreMit, totScoreCfd, checkNextOfftargets,
                                mismatches[lane], dist, occBuf[lane], searchSignature, sigBuf[lane]);
                            if (!checkNextOfftargets) break;
                        }
                    }
                    // Scalar tail also uses the same per-guide deduplication
                    // set and threshold state as every other selected slice.
                    for (; j < bucket.numCandidates && checkNextOfftargets; ++j) {
                        uint64_t offTargetSignature, globalId, occurrences;
                        readCandidate(candidate, idBits, offTargetSignature, globalId, occurrences);
                        const uint64_t xored = searchSignature ^ offTargetSignature;
                        const uint64_t mismatches =
                            ((xored & 0xAAAAAAAAAAAAAAAAULL) >> 1) |
                            (xored & 0x5555555555555555ULL);
                        const uint64_t dist = popcount64(mismatches);
                        if (dist > maxDist || seenOfftargetAlready(
                                seenOfftargets, globalId, offTargetSignature, occurrences))
                            continue;
                        accumulate_scores(totScoreMit, totScoreCfd, checkNextOfftargets,
                            mismatches, dist, occurrences, searchSignature, offTargetSignature);
                    }
                }
                results[searchIdx] = QueryResult{
                    10000.0 / (100.0 + totScoreMit),
                    10000.0 / (100.0 + totScoreCfd), !checkNextOfftargets};
            } catch (...) {
                queryErrors[searchIdx] = std::current_exception();
            }
        }
    }
    for (const auto& error : queryErrors)
        if (error) std::rethrow_exception(error);

    // One completed batch output, in query order. Rows match the reference:
    // sequence<TAB>MIT<TAB>CFD; disabled methods use -1. Early-stopped scores
    // describe the stopping point, not complete below-threshold scores.
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    size_t stoppedQueries = 0;
    for (size_t i = 0; i < queryCount; ++i) {
        std::cout << querySequences[i] << '\t';
        if (calcMit) std::cout << results[i].mit;
        else std::cout << "-1";
        std::cout << '\t';
        if (calcCfd) std::cout << results[i].cfd;
        else std::cout << "-1";
        std::cout << '\n';
        stoppedQueries += results[i].stoppedEarly;
    }
    if (!std::cout) throw std::runtime_error("Failed writing scores to stdout");
    std::cerr << "Scored " << queryCount << " guides; early-stopped "
              << stoppedQueries << '\n';
    return 0;
}

int main(int argc, char** argv) {
    try {
        return runMapper(argc, argv);
    } catch (const std::exception& error) {
        std::fprintf(stderr, "ERROR: %s\n", error.what());
        return 1;
    }
}
