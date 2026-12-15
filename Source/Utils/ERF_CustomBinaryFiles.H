#ifndef ERF_CUSTOMBINARYFILES_H_
#define ERF_CUSTOMBINARYFILES_H_

/**
 * \file ERF_CustomBinaryFiles.H
 *
 * The folders of custom binary files that the lateral and surface forcing read
 * (erf.custom_binary.boundary_data_dir, erf.custom_binary.surface_data_dir).  Nothing inside a
 * file records its time: the forcing takes the files of a folder in alphabetical order, one every
 * erf.custom_binary.data_interval_in_hrs.  erftools writes the time into each file's name, which
 * is checked here against that assumption.
 */

#include <AMReX.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <regex>
#include <set>
#include <string>
#include <vector>

namespace custom_binary_files {

/**
 * Days since 1970-01-01 of a date of the proleptic Gregorian calendar (H. Hinnant's
 * days_from_civil).
 */
inline long
days_from_civil (long y, long m, long d)
{
    y -= (m <= 2) ? 1 : 0;
    const long era = (y >= 0 ? y : y - 399) / 400;
    const long yoe = y - era * 400;
    const long doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
    const long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return era * 146097 + doe - 719468;
}

/**
 * The time a file holds data for, in hours since 1970-01-01, from its name: erftools ends a name
 * with YYYY_MM_DD_HH_MM.bin (ERA5) or YYYY_MM_DD_HH_MM_FFF.bin, FFF being the forecast hour from
 * that time (GFS).
 *
 * @param[in]  path  the file
 * @param[out] hours its time
 * @return whether the name gives a time
 */
inline bool
time_from_name (const std::string& path, double& hours)
{
    static const std::regex pattern(R"((\d{4})_(\d{2})_(\d{2})_(\d{2})_(\d{2})(?:_(\d{3}))?\.bin$)");
    const std::string name = std::filesystem::path(path).filename().string();
    std::smatch m;
    if (!std::regex_search(name, m, pattern)) { return false; }
    const long day = days_from_civil(std::stol(m[1]), std::stol(m[2]), std::stol(m[3]));
    hours = 24.0 * double(day) + std::stod(m[4]) + std::stod(m[5]) / 60.0;
    if (m[6].matched) { hours += std::stod(m[6]); }
    return true;
}

/**
 * The .bin files of a folder, sorted by name, as the forcing takes them.  The first time a
 * folder is listed, the times in the names are checked: consecutive files must be
 * interval_hrs apart, or the forcing would take each at the wrong time.  If any name does not
 * give a time, the check is skipped with a warning.
 *
 * @param[in] folder       the folder
 * @param[in] interval_hrs erf.custom_binary.data_interval_in_hrs
 * @param[in] key          the input that names the folder, for the messages
 * @return the paths of the files
 */
inline std::vector<std::string>
list_files (const std::string& folder, double interval_hrs, const std::string& key)
{
    namespace fs = std::filesystem;
    if (!fs::exists(folder) || !fs::is_directory(folder)) {
        amrex::Abort(key + ": the folder '" + folder + "' does not exist or is not a directory");
    }

    std::vector<std::string> files;
    for (const auto& entry : fs::directory_iterator(folder)) {
        if (!entry.is_regular_file()) { continue; }
        const std::string name = entry.path().filename().string();
        if (name.size() >= 4 && name.substr(name.size() - 4) == ".bin") {
            files.push_back(entry.path().string());
        }
    }
    std::sort(files.begin(), files.end());
    if (files.empty()) {
        amrex::Abort(key + ": no .bin files in the folder '" + folder + "'");
    }

    static std::set<std::string> checked;
    if (checked.insert(folder).second) {
        std::vector<double> t(files.size());
        bool have_times = true;
        for (std::size_t n = 0; n < files.size() && have_times; ++n) {
            have_times = time_from_name(files[n], t[n]);
        }
        if (!have_times) {
            amrex::Print() << "WARNING: " << key << ": the names of the files in '" << folder
                           << "' do not all end in YYYY_MM_DD_HH_MM.bin, so their times are not checked;"
                           << " they are taken in alphabetical order, one every " << interval_hrs
                           << " hours" << std::endl;
        } else {
            for (std::size_t n = 1; n < files.size(); ++n) {
                if (std::abs((t[n] - t[n-1]) - interval_hrs) > 1.e-6) {
                    amrex::Abort(key + ": the files are taken one every erf.custom_binary.data_interval_in_hrs = " +
                                 std::to_string(interval_hrs) + " hours, in alphabetical order, but by their names " +
                                 fs::path(files[n-1]).filename().string() + " and " +
                                 fs::path(files[n]).filename().string() + " are " +
                                 std::to_string(t[n] - t[n-1]) + " hours apart.  Check that the folder holds "
                                 "one source's files, with none missing and no others.");
                }
            }
        }
    }
    return files;
}

} // namespace custom_binary_files

#endif
