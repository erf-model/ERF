/**
 * \file ERF_SourceCommit.H
 */
#ifndef ERF_SOURCE_COMMIT_H_
#define ERF_SOURCE_COMMIT_H_

/**
 * The ERF commit this executable was built from, as given at configure time
 * by -DERF_SOURCE_COMMIT=<commit> for a source tree with no .git (a source
 * tarball, as container builds use), where git describe has nothing to read.
 *
 * Returns "" when it was not given, so callers guard on strlen() > 0 exactly
 * as they do for the build-info hashes.
 */
const char* ERFSourceCommit ();

/**
 * The ERF commit to record: AMReX's build-info git hash when the build had one,
 * otherwise ERFSourceCommit(). job_info, --describe and --describe-json all use it,
 * so the three name the same commit. Returns "" when neither is known.
 */
const char* ERFCommit ();

#endif
