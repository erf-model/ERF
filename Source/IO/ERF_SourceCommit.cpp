#include "ERF_SourceCommit.H"

#include <AMReX_buildInfo.H>

#include <cstring>

// A build from a source tarball has no .git, so AMReX's generate_buildinfo()
// leaves ERF's hash slot empty and job_info names no ERF commit. CMake takes
// the commit from the ERF_SOURCE_COMMIT cache string instead and hands it to
// this one file as a compile definition, as it does for the Noah-MP hash.
const char*
ERFSourceCommit ()
{
#if defined(ERF_SOURCE_COMMIT)
    return ERF_SOURCE_COMMIT;
#else
    return "";
#endif
}

const char*
ERFCommit ()
{
    const char* git = amrex::buildInfoGetGitHash(1);
    return (git != nullptr && std::strlen(git) > 0) ? git : ERFSourceCommit();
}
