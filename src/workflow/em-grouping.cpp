// The grouping functions `em --read-groupings 1` calls. This branch has no k-mer grouping (the
// `grouping` command and workflow/groupGeneration.cpp are switched off), so em cannot group the
// reads itself: it reads groupMap/groups made beforehand from <out dir>/grouping. If the grouping
// command is switched back on, setGroupGenerationDefaults here and in groupGeneration.cpp collide;
// keep groupGeneration.cpp's and drop this one.
#include "GroupGenerator.h"
#include "LocalParameters.h"

void setGroupGenerationDefaults(LocalParameters & par) {
    (void) par;
}

bool prepareGroupGeneration(LocalParameters & par, const std::string & commonKmerDb, std::string & error,
                            bool adoptDbKmerSettings) {
    (void) par;
    (void) commonKmerDb;
    (void) adoptDbKmerSettings;
    error = "em cannot group the reads in this branch, which has no k-mer grouping. Make groupMap and\n"
            "       groups with `metabuli grouping` of the em-abundance-estimation branch (or Metamoim), put\n"
            "       them into <out dir>/grouping and run em without --query-file and --common-kmer-db.";
    return false;
}

bool runReadGrouping(LocalParameters & par,
                     const std::vector<std::string> & queryFiles,
                     const std::string & commonKmerDb,
                     const std::string & outDir) {
    (void) par;
    (void) queryFiles;
    (void) commonKmerDb;
    (void) outDir;
    return false;
}
