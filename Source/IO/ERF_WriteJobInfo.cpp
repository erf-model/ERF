/**
 * \file ERF_WriteJobInfo.cpp
 */
#include <ERF.H>
#include <ERF_InputsName.H>
#include <ERF_EpochTime.H>
#include <AMReX_buildInfo.H>
#include <ERF_Provenance.H>
#include <ERF_NoahMPGitHash.H>
#include <ERF_SourceCommit.H>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <iomanip>

namespace {
// The batch scheduler that started this run, from the job id it puts in the environment, as (scheduler name, job id); empty when none did.
// The job id is unique within a scheduler at one site; with the site (ERF_SITE) it names the job across sites.
// Flux comes first: it often runs inside another scheduler's allocation, whose job id would name the allocation, not the run.
std::pair<std::string, std::string>
scheduler_job ()
{
    static const char* vars[][2] = {
        {"flux", "FLUX_JOB_ID"}, {"slurm", "SLURM_JOB_ID"}, {"pbs", "PBS_JOBID"}, {"lsf", "LSB_JOBID"},
        {"cobalt", "COBALT_JOBID"}, {"aws-batch", "AWS_BATCH_JOB_ID"}};
    for (const auto& v : vars) {
        const char* id = std::getenv(v[1]);
        if (id != nullptr && id[0] != '\0') { return {v[0], id}; }
    }
    return {"", ""};
}

// The Workflow Information section from the file named by erf.job_info_extra, read once, at the run's first job_info, so
// every job_info of the run carries the same section even if the workflow changes or removes the file during the run.
const std::string&
workflow_information (const std::string& extra_file)
{
    static const std::string section = [&extra_file] {
        std::ostringstream os;
        // Copied line by line, never by rdbuf(): inserting an empty stream sets failbit on the output and drops every later write.
        // A line equal to a provenance marker would make a second provenance block, which a restart reads as malformed lineage.
        std::error_code ec;
        std::ifstream extra;
        if (std::filesystem::is_regular_file(extra_file, ec)) { extra.open(extra_file); }
        if (extra.is_open()) {
            std::string line;
            while (std::getline(extra, line)) {
                std::string bare = (!line.empty() && line.back() == '\r') ? line.substr(0, line.size() - 1) : line;
                if (bare == erf_provenance::provenance_begin || bare == erf_provenance::provenance_end) {
                    os << "(a provenance marker line in erf.job_info_extra was left out)\n";
                } else {
                    os << line << "\n";
                }
            }
            // getline also stops on a read error; say so, or a cut-off section looks complete
            if (extra.bad()) {
                os << "(erf.job_info_extra = " << extra_file << " could not be read to the end)\n";
            }
        } else {
            os << "(erf.job_info_extra = " << extra_file << " could not be read)\n";
        }
        return os.str();
    }();
    return section;
}
}

using namespace amrex;

void
ERF::writeJobInfo (const std::string& dir,
                   erf_provenance::ArtifactType artifact_type,
                   int artifact_step,
                   double artifact_time_seconds) const
{
    if (!ParallelDescriptor::IOProcessor()) {
        return;
    }

    // job_info file with details about the run
    std::ofstream jobInfoFile;
    std::string FullPathJobInfoFile = dir;
    FullPathJobInfoFile += "/job_info";
    jobInfoFile.open(FullPathJobInfoFile.c_str(), std::ios::out | std::ios::trunc);
    if (!jobInfoFile.good()) {
        FileOpenFailed(FullPathJobInfoFile);
    }

    erf_provenance::ProvenanceRecord provenance;
    provenance.execution = execution_provenance;
    provenance.artifact.artifact_uuid = erf_provenance::generate_uuid_v4();
    provenance.artifact.artifact_type = artifact_type;
    provenance.artifact.artifact_step = artifact_step;
    provenance.artifact.artifact_time_seconds = artifact_time_seconds;
    provenance.artifact.artifact_created_utc = erf_provenance::current_utc();

    std::string PrettyLine = "==================================================="
      "============================\n";
    std::string OtherLine = "----------------------------------------------------"
      "----------------------------\n";
    std::string SkipSpace = "        ";

    // job information
    jobInfoFile << PrettyLine;
    jobInfoFile << " ERF Job Information\n";
    jobInfoFile << PrettyLine;

    jobInfoFile << erf_provenance::serialize_provenance_block(provenance);
    jobInfoFile << "\n";

    jobInfoFile << "inputs file: " << inputs_name << "\n\n";

    // Where the run ran: the site the builder or workflow names (ERF_SITE), and the batch scheduler's job, when there is one.
    const char* site = std::getenv("ERF_SITE");
    if (site != nullptr && site[0] != '\0') {
        jobInfoFile << "site:                    " << site << "\n";
    }
    const auto sched = scheduler_job();
    if (!sched.first.empty()) {
        jobInfoFile << "scheduler:               " << sched.first << "\n";
        jobInfoFile << "scheduler job id:        " << sched.second << "\n";
    }

    jobInfoFile << "number of MPI processes: "
                << ParallelDescriptor::NProcs() << "\n";
#ifdef _OPENMP
    jobInfoFile << "number of threads:       " << omp_get_max_threads() << "\n";
#endif

    jobInfoFile << "\n";
    jobInfoFile << "CPU time used since start of simulation (CPU-hours): "
                << getCPUTime() / Real(3600.0);

    jobInfoFile << "\n\n";

    if (use_datetime) {
        const std::string dt_format = "%Y-%m-%d %H:%M:%S"; // ISO 8601 standard
        jobInfoFile << "Simulation time: " << getTimestamp(start_time+artifact_time_seconds, dt_format) << "\n";
        jobInfoFile << "\n\n";
    }

    // Output information
    jobInfoFile << PrettyLine;
    jobInfoFile << " Output Information\n";
    jobInfoFile << PrettyLine;

    jobInfoFile << "artifact type:    "
                << erf_provenance::artifact_type_token(artifact_type) << "\n";
    jobInfoFile << "artifact step:    " << artifact_step << "\n";
    const auto existing_precision = jobInfoFile.precision();
    jobInfoFile << std::setprecision(17)
                << "simulation time:  " << artifact_time_seconds << "\n";
    jobInfoFile.precision(existing_precision);

    time_t now = time(nullptr);

    // Convert now to tm struct for local timezone
    tm* localtm = localtime(&now);
    jobInfoFile << "output data / time: " << asctime(localtm);

    std::string currentDir = FileSystem::CurrentPath();
    jobInfoFile << "output dir:         " << currentDir << "\n";

    jobInfoFile << "\n\n";

    // build information
    jobInfoFile << PrettyLine;
    jobInfoFile << " Build Information\n";
    jobInfoFile << PrettyLine;

    jobInfoFile << "build date:    " << buildInfoGetBuildDate() << "\n";
    jobInfoFile << "build machine: " << buildInfoGetBuildMachine() << "\n";
    jobInfoFile << "build dir:     " << buildInfoGetBuildDir() << "\n";
    jobInfoFile << "AMReX dir:     " << buildInfoGetAMReXDir() << "\n";

    jobInfoFile << "\n";

    jobInfoFile << "COMP:          " << buildInfoGetComp() << "\n";
    jobInfoFile << "COMP version:  " << buildInfoGetCompVersion() << "\n";

    jobInfoFile << "\n";

    for (int n = 1; n <= buildInfoGetNumModules(); n++) {
      jobInfoFile << buildInfoGetModuleName(n) << ": "
                  << buildInfoGetModuleVal(n) << "\n";
    }

    jobInfoFile << "\n";

    const char* githash2 = buildInfoGetGitHash(2);
    const char* githash3 = NoahMPGitHash();
    // a source tree with no .git records the commit the builder gave (-DERF_SOURCE_COMMIT), under the same key so readers need no change
    if (strlen(ERFCommit()) > 0) {
      jobInfoFile << "ERF       git hash: " << ERFCommit() << "\n";
    }
    if (strlen(githash2) > 0) {
      jobInfoFile << "AMReX       git hash: " << githash2 << "\n";
    }
    if (strlen(githash3) > 0) {
      jobInfoFile << "Noah-MP   git hash: " << githash3 << "\n";
    }

    const char* buildgithash = buildInfoGetBuildGitHash();
    const char* buildgitname = buildInfoGetBuildGitName();
    if (strlen(buildgithash) > 0) {
      jobInfoFile << buildgitname << " git hash: " << buildgithash << "\n";
    }

    jobInfoFile << "\n\n";

    // grid information
    jobInfoFile << PrettyLine;
    jobInfoFile << " Grid Information\n";
    jobInfoFile << PrettyLine;

    int f_lev = finest_level;

    for (int i = 0; i <= f_lev; i++) {
      jobInfoFile << " level: " << i << "\n";
      jobInfoFile << "   number of boxes = " << grids[i].size() << "\n";
      jobInfoFile << "   maximum zones   = ";
      for (int n = 0; n < AMREX_SPACEDIM; n++) {
        jobInfoFile << geom[i].Domain().length(n) << " ";
      }
      jobInfoFile << "\n\n";
    }

    jobInfoFile << " Boundary conditions\n";

    jobInfoFile << "   -x: " << domain_bc_type[0] << "\n";
    jobInfoFile << "   +x: " << domain_bc_type[3] << "\n";
    jobInfoFile << "   -y: " << domain_bc_type[1] << "\n";
    jobInfoFile << "   +y: " << domain_bc_type[4] << "\n";
    jobInfoFile << "   -z: " << domain_bc_type[2] << "\n";
    jobInfoFile << "   +z: " << domain_bc_type[5] << "\n";

    jobInfoFile << "\n\n";

    // What a workflow knows and ERF does not (an image digest, forcing files' hashes, an ensemble member's name): the file named by
    // erf.job_info_extra is copied in as its own section, line for line, in every job_info the run writes (read once, at the first).
    // ERF does not read it otherwise.
    std::string extra_file;
    ParmParse pp_extra("erf");
    if (pp_extra.query("job_info_extra", extra_file) && !extra_file.empty()) {
        jobInfoFile << PrettyLine;
        jobInfoFile << " Workflow Information\n";
        jobInfoFile << PrettyLine;
        jobInfoFile << workflow_information(extra_file);
        jobInfoFile << "\n\n";
    }

    // runtime parameters
    jobInfoFile << PrettyLine;
    jobInfoFile << " Inputs File Parameters\n";
    jobInfoFile << PrettyLine;

    ParmParse::dumpTable(jobInfoFile, true);
    jobInfoFile.close();
}

void
ERF::writeBuildInfo (std::ostream& os)
{
    std::string PrettyLine = std::string(78, '=') + "\n";
    std::string OtherLine = std::string(78, '-') + "\n";
    std::string SkipSpace = std::string(8, ' ');

    // build information
    os << PrettyLine;
    os << " ERF Build Information\n";
    os << PrettyLine;

    os << "build date:    " << buildInfoGetBuildDate() << "\n";
    os << "build machine: " << buildInfoGetBuildMachine() << "\n";
    os << "build dir:     " << buildInfoGetBuildDir() << "\n";
    os << "AMReX dir:     " << buildInfoGetAMReXDir() << "\n";

    os << "\n";

    os << "COMP:          " << buildInfoGetComp() << "\n";
    os << "COMP version:  " << buildInfoGetCompVersion() << "\n";

    os << "C++ compiler:  " << buildInfoGetCXXName() << "\n";
    os << "C++ flags:     " << buildInfoGetCXXFlags() << "\n";

    os << "\n";

    os << "Link flags:    " << buildInfoGetLinkFlags() << "\n";
    os << "Libraries:     " << buildInfoGetLibraries() << "\n";

    os << "\n";

    for (int n = 1; n <= buildInfoGetNumModules(); n++) {
      os << buildInfoGetModuleName(n) << ": "
         << buildInfoGetModuleVal(n) << "\n";
    }

    os << "\n";
    const char* githash2 = buildInfoGetGitHash(2);
    const char* githash3 = NoahMPGitHash();
    if (strlen(ERFCommit()) > 0) {
      os << "ERF       git hash: " << ERFCommit() << "\n";
    }
    if (strlen(githash2) > 0) {
      os << "AMReX       git hash: " << githash2 << "\n";
    }
    if (strlen(githash3) > 0) {
      os << "Noah-MP   git hash: " << githash3 << "\n";
    }

    const char* buildgithash = buildInfoGetBuildGitHash();
    const char* buildgitname = buildInfoGetBuildGitName();
    if (strlen(buildgithash) > 0) {
      os << buildgitname << " git hash: " << buildgithash << "\n";
    }

    os << "\n";
    os << " ERF Compile time variables: \n";

    os << "\n";
    os << " ERF Defines: \n";
#ifdef _OPENMP
    os << std::setw(35) << std::left << "_OPENMP " << std::setw(6) << "ON"
       << std::endl;
#else
    os << std::setw(35) << std::left << "_OPENMP " << std::setw(6) << "OFF"
       << std::endl;
#endif

#ifdef MPI_VERSION
    os << std::setw(35) << std::left << "MPI_VERSION " << std::setw(6)
       << MPI_VERSION << std::endl;
#else
    os << std::setw(35) << std::left << "MPI_VERSION " << std::setw(6)
       << "UNDEFINED" << std::endl;
#endif

#ifdef MPI_SUBVERSION
    os << std::setw(35) << std::left << "MPI_SUBVERSION " << std::setw(6)
       << MPI_SUBVERSION << std::endl;
#else
    os << std::setw(35) << std::left << "MPI_SUBVERSION " << std::setw(6)
       << "UNDEFINED" << std::endl;
#endif

    os << "\n\n";
}
