#!/bin/sh
#
# Run one test with a temporary directory of its own: the launcher of the gtest suites in an MPI
# build (see erf_register_gtest_suite in CMakeLists.txt).
#
# A unit test starts MPI on its own, without mpiexec, and Open MPI keeps its session directory
# under $TMPDIR, in a directory shared by every process of the user on the host. When ctest runs
# tests concurrently, one test finishing can remove that shared directory while another is
# creating its own inside it, and the second test then fails in MPI_Init ("A call to mkdir was
# unable to create the desired directory"). A directory per test leaves nothing to share.
#
# The directory is made under /tmp, not under $TMPDIR: on macOS $TMPDIR is a long path, and
# Open MPI's sockets under it can exceed the length limit of a socket path.
#
dir=$(mktemp -d /tmp/erf-test.XXXXXX) || exit 1
TMPDIR=$dir "$@"
status=$?
rm -rf "$dir"
exit $status
