#include "ERF_RRTMGP_AMReXLoad.H"
#include "ERF_NCInterface.H"

#include <AMReX_BLassert.H>
#include <AMReX_GpuLaunch.H>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <limits>

namespace rrtmgp::amrex_port {

namespace {

using RealT = amrex::Real;

// A host table, row-major like the views RRTMGP reads into
template <typename T, int N>
struct HostArray
{
    std::array<int, N> n {};
    std::vector<T>     v;

    [[nodiscard]] long size () const
    {
        long s = 1;
        for (int e : n) { s *= e; }
        return s;
    }

    template <typename... Ints>
    T& operator() (Ints... idx)
    {
        static_assert(sizeof...(Ints) == N, "HostArray: wrong number of indices");
        const int i[N] = {static_cast<int>(idx)...};
        long off = i[0];
        for (int d = 1; d < N; ++d) { off = off * n[d] + i[d]; }
        return v[off];
    }

    template <typename... Ints>
    T const& operator() (Ints... idx) const { return const_cast<HostArray&>(*this)(idx...); }
};

// A host table of shape a_n, zero-initialized like a new Kokkos view
template <typename T, int N>
HostArray<T, N>
make_host (std::array<int, N> const& a_n)
{
    HostArray<T, N> a;
    a.n = a_n;
    a.v.assign(a.size(), T(0));
    return a;
}

ncutils::NCVar
find_var (ncutils::NCFile const& f, std::string const& name, std::string const& file)
{
    if (!f.has_var(name)) {
        amrex::Abort("rrtmgp: there is no variable " + name + " in " + file);
    }
    return f.var(name);
}

/*
 * A variable read as RRTMGP's SimpleNetCDF reads it into a LayoutRight view: with
 * the dimensions in reverse order, and with integers, which are indices, made
 * 0-based unless is_index is false
 */
template <typename T, int N>
HostArray<T, N>
read_array (ncutils::NCFile const& f, std::string const& name, std::string const& file,
            bool is_index = true)
{
    auto var = find_var(f, name, file);
    auto shape = var.shape();
    if (int(shape.size()) != N) {
        amrex::Abort("rrtmgp: variable " + name + " in " + file + " has the wrong rank");
    }
    std::array<int, N> n;
    for (int d = 0; d < N; ++d) { n[d] = int(shape[N-1-d]); }
    auto a = make_host<T, N>(n);
    std::vector<T> raw(a.size());
    if (!raw.empty()) { var.get(raw.data()); }

    // raw is a in column-major order
    for (long off = 0; off < a.size(); ++off) {
        long r = off;
        long dst = 0;
        std::array<int, N> i;
        for (int d = 0; d < N; ++d) { i[d] = int(r % n[d]); r /= n[d]; }
        for (int d = 0; d < N; ++d) { dst = dst * n[d] + i[d]; }
        a.v[dst] = raw[off];
        if constexpr (std::is_same_v<T, int>) {
            if (is_index) { a.v[dst] -= 1; }
        }
    }
    return a;
}

// A logical variable, stored as integers that are 1 for true
HostArray<int, 1>
read_flags (ncutils::NCFile const& f, std::string const& name, std::string const& file)
{
    auto a = read_array<int, 1>(f, name, file, false);
    for (auto& x : a.v) { x = (x == 1) ? 1 : 0; }
    return a;
}

RealT
read_scalar (ncutils::NCFile const& f, std::string const& name, std::string const& file)
{
    RealT x = 0;
    find_var(f, name, file).get(&x);
    return x;
}

// A character array (nstr,strlen) as strings, dropping white space as char2d_to_string1d does
std::vector<std::string>
read_strings (ncutils::NCFile const& f, std::string const& name, std::string const& file)
{
    auto var = find_var(f, name, file);
    auto shape = var.shape();
    if (shape.size() != 2) {
        amrex::Abort("rrtmgp: variable " + name + " in " + file + " is not a list of strings");
    }
    std::vector<char> c(shape[0] * shape[1]);
    if (!c.empty()) { var.get(c.data(), {0, 0}, {shape[0], shape[1]}); }
    std::vector<std::string> out(shape[0]);
    for (size_t j = 0; j < shape[0]; ++j) {
        for (size_t i = 0; i < shape[1]; ++i) {
            const char ch = c[j * shape[1] + i];
            if (!std::isspace(static_cast<unsigned char>(ch))) { out[j] += ch; }
        }
    }
    return out;
}

template <typename T, int N>
void
to_device (DeviceArray<T, N>& dst, HostArray<T, N> const& src)
{
    dst.define(src.v.data(), src.n);
}

void
to_device (DeviceArray<bool, 1>& dst, HostArray<int, 1> const& src)
{
    std::unique_ptr<bool[]> b(new bool[std::max(src.size(), 1L)]);
    for (long i = 0; i < src.size(); ++i) { b[i] = (src.v[i] != 0); }
    dst.define(b.get(), src.n);
}

using lw_driver_detail::find_name;

bool
has_name (std::string const& name, std::vector<std::string> const& names)
{
    return find_name(name, names) >= 0;
}

// The minor-gas tables of one part of the atmosphere, as in the file or reduced
struct MinorTables
{
    std::vector<std::string> minor_gases;
    std::vector<std::string> scaling_gas;
    HostArray<RealT, 3> kminor;
    HostArray<int, 2>   minor_limits_gpt;
    HostArray<int, 1>   minor_scales_with_density;
    HostArray<int, 1>   scale_by_complement;
    HostArray<int, 1>   kminor_start;
};

MinorTables
read_minor (ncutils::NCFile const& f, std::string const& atm, std::string const& file)
{
    MinorTables m;
    m.minor_gases               = read_strings(f, "minor_gases_" + atm, file);
    m.scaling_gas               = read_strings(f, "scaling_gas_" + atm, file);
    m.kminor                    = read_array<RealT, 3>(f, "kminor_" + atm, file);
    m.minor_limits_gpt          = read_array<int, 2>(f, "minor_limits_gpt_" + atm, file);
    m.minor_scales_with_density = read_flags(f, "minor_scales_with_density_" + atm, file);
    m.scale_by_complement       = read_flags(f, "scale_by_complement_" + atm, file);
    m.kminor_start              = read_array<int, 1>(f, "kminor_start_" + atm, file);
    return m;
}

// Keep only the minor gases that are available, as GasOpticsRRTMGPK::reduce_minor_arrays
MinorTables
reduce_minor (MinorTables const& m, std::vector<std::string> const& available_gases,
              std::vector<std::string> const& gas_minor, std::vector<std::string> const& identifier_minor)
{
    const int nm = int(m.minor_gases.size());
    int tot_g = 0;
    int red_nm = 0;
    std::vector<bool> gas_is_present(nm);
    for (int i = 0; i < nm; ++i) {
        const int idx_mnr = find_name(m.minor_gases[i], identifier_minor);
        if (idx_mnr < 0) {
            amrex::Abort("rrtmgp: minor gas " + m.minor_gases[i] + " has no identifier");
        }
        gas_is_present[i] = has_name(gas_minor[idx_mnr], available_gases);
        if (gas_is_present[i]) {
            tot_g += m.minor_limits_gpt(1,i) - m.minor_limits_gpt(0,i) + 1;
            ++red_nm;
        }
    }

    MinorTables r;
    r.kminor                    = make_host<RealT, 3>({tot_g, m.kminor.n[1], m.kminor.n[2]});
    r.minor_limits_gpt          = make_host<int, 2>({2, red_nm});
    r.minor_scales_with_density = make_host<int, 1>({red_nm});
    r.scale_by_complement       = make_host<int, 1>({red_nm});
    r.kminor_start              = make_host<int, 1>({red_nm});

    if (red_nm == nm) {
        if (r.kminor.size() != m.kminor.size()) {
            amrex::Abort("rrtmgp: the minor-gas g-point limits do not match kminor");
        }
        r.minor_gases               = m.minor_gases;
        r.scaling_gas               = m.scaling_gas;
        r.kminor.v                  = m.kminor.v;
        r.minor_limits_gpt.v        = m.minor_limits_gpt.v;
        r.minor_scales_with_density = m.minor_scales_with_density;
        r.scale_by_complement       = m.scale_by_complement;
        r.kminor_start              = m.kminor_start;
        return r;
    }

    int slot = 0;
    for (int i = 0; i < nm; ++i) {
        if (gas_is_present[i]) {
            r.minor_gases.push_back(m.minor_gases[i]);
            r.scaling_gas.push_back(m.scaling_gas[i]);
            r.minor_scales_with_density(slot) = m.minor_scales_with_density(i);
            r.scale_by_complement      (slot) = m.scale_by_complement(i);
            r.kminor_start             (slot) = m.kminor_start(i);
            ++slot;
        }
    }

    slot = -1;
    int n_elim = 0;
    for (int i = 0; i < nm; ++i) {
        const int ng = m.minor_limits_gpt(1,i) - m.minor_limits_gpt(0,i) + 1;
        if (gas_is_present[i]) {
            ++slot;
            r.minor_limits_gpt(0,slot) = m.minor_limits_gpt(0,i);
            r.minor_limits_gpt(1,slot) = m.minor_limits_gpt(1,i);
            r.kminor_start(slot)       = m.kminor_start(i) - n_elim;
            for (int l = 0; l < m.kminor.n[2]; ++l) {
                for (int k = 0; k < m.kminor.n[1]; ++k) {
                    for (int j = 0; j < ng; ++j) {
                        r.kminor(r.kminor_start(slot)+j,k,l) = m.kminor(m.kminor_start(i)+j,k,l);
                    }
                }
            }
        } else {
            n_elim += ng;
        }
    }
    return r;
}

// The minor-gas tables of the driver, with the gas indices of create_idx_minor(_scaling)
void
set_minor (typename RadTables<RealT>::Minor& dst, MinorTables const& r,
           std::vector<std::string> const& gas_names,
           std::vector<std::string> const& gas_minor, std::vector<std::string> const& identifier_minor)
{
    const int n = int(r.minor_gases.size());
    auto idx_minor         = make_host<int, 1>({n});
    auto idx_minor_scaling = make_host<int, 1>({int(r.scaling_gas.size())});
    for (int i = 0; i < n; ++i) {
        const int idx_mnr = find_name(r.minor_gases[i], identifier_minor);
        idx_minor(i) = find_name(gas_minor[idx_mnr], gas_names);
    }
    for (int i = 0; i < int(r.scaling_gas.size()); ++i) {
        // -1 if there is no interacting gas
        idx_minor_scaling(i) = find_name(r.scaling_gas[i], gas_names);
    }
    to_device(dst.kminor                   , r.kminor);
    to_device(dst.minor_limits_gpt         , r.minor_limits_gpt);
    to_device(dst.minor_scales_with_density, r.minor_scales_with_density);
    to_device(dst.scale_by_complement      , r.scale_by_complement);
    to_device(dst.idx_minor                , idx_minor);
    to_device(dst.idx_minor_scaling        , idx_minor_scaling);
    to_device(dst.kminor_start             , r.kminor_start);
}

// All distinct pairs of key species, as GasOpticsRRTMGPK::create_flavor
HostArray<int, 2>
create_flavor (HostArray<int, 3> const& key_species)
{
    const int nlist = key_species.n[2] * 2;
    auto list = make_host<int, 2>({2, nlist});
    int i = 0;
    for (int ibnd = 0; ibnd < key_species.n[2]; ++ibnd) {
        for (int iatm = 0; iatm < key_species.n[0]; ++iatm, ++i) {
            list(0,i) = key_species(0,iatm,ibnd);
            list(1,i) = key_species(1,iatm,ibnd);
        }
    }
    // A band with no key species uses the pair (1,1)
    for (i = 0; i < nlist; ++i) {
        if (list(0,i) == -1 && list(1,i) == -1) {
            list(0,i) = 1;
            list(1,i) = 1;
        }
    }
    auto is_new = [&] (int ii) {
        for (int j = 0; j < ii; ++j) {
            if (list(0,j) == list(0,ii) && list(1,j) == list(1,ii)) { return false; }
        }
        return true;
    };
    int nflav = 0;
    for (i = 0; i < nlist; ++i) {
        if (is_new(i)) { ++nflav; }
    }
    auto flavor = make_host<int, 2>({2, nflav});
    int iflav = 0;
    for (i = 0; i < nlist; ++i) {
        if (is_new(i)) {
            flavor(0,iflav) = list(0,i);
            flavor(1,iflav) = list(1,i);
            ++iflav;
        }
    }
    return flavor;
}

// The flavor of each g-point, as GasOpticsRRTMGPK::create_gpoint_flavor
HostArray<int, 2>
create_gpoint_flavor (HostArray<int, 3> const& key_species, HostArray<int, 1> const& gpt2band,
                      HostArray<int, 2> const& flavor)
{
    const int ngpt = gpt2band.n[0];
    auto gpoint_flavor = make_host<int, 2>({2, ngpt});
    for (int igpt = 0; igpt < ngpt; ++igpt) {
        for (int iatm = 0; iatm < 2; ++iatm) {
            int pair2flavor = -1;
            for (int iflav = 0; iflav < flavor.n[1]; ++iflav) {
                int key_species1 = key_species(0,iatm,gpt2band(igpt));
                int key_species2 = key_species(1,iatm,gpt2band(igpt));
                if (key_species1 == -1 && key_species2 == -1) {
                    key_species1 = 1;
                    key_species2 = 1;
                }
                if (flavor(0,iflav) == key_species1 && flavor(1,iflav) == key_species2) {
                    pair2flavor = iflav;
                }
            }
            gpoint_flavor(iatm,igpt) = pair2flavor;
        }
    }
    return gpoint_flavor;
}

/*
 * The k-distribution, as load_and_init with GasOpticsRRTMGPK::load and
 * init_abs_coeffs: a LW one with internal sources (Planck tables) if lw is true, and
 * otherwise a SW one with external sources (solar source and Rayleigh tables)
 */
void
load_gas_optics (RadTables<RealT>& t, std::string const& file,
                 std::vector<std::string> const& available_gases, bool lw)
{
    auto f = ncutils::NCFile::open(file);

    if (lw != f.has_var("totplnk")) {
        amrex::Abort("rrtmgp: " + file + " is not a " + (lw ? "longwave" : "shortwave") + " k-distribution");
    }
    if (lw && f.has_var("rayl_lower")) {
        amrex::Abort("rrtmgp: the AMReX LW driver does not support Rayleigh scattering tables in " + file);
    }

    const auto file_gas_names   = read_strings(f, "gas_names", file);
    const auto gas_minor        = read_strings(f, "gas_minor", file);
    const auto identifier_minor = read_strings(f, "identifier_minor", file);
    const auto key_species      = read_array<int, 3>(f, "key_species", file);
    const auto band2gpt         = read_array<int, 2>(f, "bnd_limits_gpt", file);
    const auto band_lims_wvn    = read_array<RealT, 2>(f, "bnd_limits_wavenumber", file);
    const auto press_ref        = read_array<RealT, 1>(f, "press_ref", file);
    const auto temp_ref         = read_array<RealT, 1>(f, "temp_ref", file);
    const RealT press_ref_trop  = read_scalar(f, "press_ref_trop", file);
    const auto vmr_ref          = read_array<RealT, 3>(f, "vmr_ref", file);
    const auto kmajor           = read_array<RealT, 4>(f, "kmajor", file);
    MinorTables minor_file[2] = {read_minor(f, "lower", file), read_minor(f, "upper", file)};

    // The bands, as OpticalPropsK::init
    if (band_lims_wvn.n[0] != 2 || band2gpt.n[0] != 2 || band2gpt.n[1] != band_lims_wvn.n[1]) {
        amrex::Abort("rrtmgp: inconsistent band limits in " + file);
    }
    t.nband = band2gpt.n[1];
    t.ngpt  = *std::max_element(band2gpt.v.begin(), band2gpt.v.end()) + 1;
    // The bands are consecutive ranges of g-points from 0, which sum_fluxes relies on
    for (int iband = 0; iband < t.nband; ++iband) {
        const int first = (iband == 0) ? 0 : band2gpt(1,iband-1) + 1;
        if (band2gpt(0,iband) != first || band2gpt(1,iband) < band2gpt(0,iband)) {
            amrex::Abort("rrtmgp: the bands of " + file + " are not consecutive ranges of g-points");
        }
    }
    auto gpt2band = make_host<int, 1>({t.ngpt});
    for (int iband = 0; iband < t.nband; ++iband) {
        for (int i = band2gpt(0,iband); i <= band2gpt(1,iband); ++i) { gpt2band(i) = iband; }
    }

    // The gases of the k-distribution that are available
    t.gas_names.clear();
    for (auto const& g : file_gas_names) {
        if (has_name(g, available_gases)) { t.gas_names.push_back(g); }
    }
    t.ngas = int(t.gas_names.size());

    // vmr_ref of those gases; gas 0 is dry air
    auto vmr_ref_red = make_host<RealT, 3>({vmr_ref.n[0], t.ngas+1, vmr_ref.n[2]});
    for (int k = 0; k < vmr_ref.n[2]; ++k) {
        for (int j = 0; j < vmr_ref.n[0]; ++j) { vmr_ref_red(j,0,k) = vmr_ref(j,0,k); }
    }
    for (int i = 0; i < t.ngas; ++i) {
        const int idx = find_name(t.gas_names[i], file_gas_names);
        for (int k = 0; k < vmr_ref.n[2]; ++k) {
            for (int j = 0; j < vmr_ref.n[0]; ++j) { vmr_ref_red(j,i+1,k) = vmr_ref(j,idx+1,k); }
        }
    }

    // The minor gases that are available
    for (int a = 0; a < 2; ++a) {
        auto const r = reduce_minor(minor_file[a], available_gases, gas_minor, identifier_minor);
        set_minor(t.minor[a], r, t.gas_names, gas_minor, identifier_minor);
    }

    // The key species as indices into the gases kept, and the flavors
    auto key_species_red = make_host<int, 3>(key_species.n);
    for (long i = 0; i < key_species.size(); ++i) {
        const int ks = key_species.v[i];
        key_species_red.v[i] = (ks != -1) ? find_name(file_gas_names[ks], t.gas_names) : -1;
    }
    const auto flavor        = create_flavor(key_species_red);
    const auto gpoint_flavor = create_gpoint_flavor(key_species_red, gpt2band, flavor);
    t.nflav = flavor.n[1];

    // Which gases are key species in some band
    std::vector<bool> is_key(t.ngas, false);
    for (int v : flavor.v) {
        if (v >= 0 && v < t.ngas) { is_key[v] = true; }
    }
    t.key_gas_names.clear();
    for (int i = 0; i < t.ngas; ++i) {
        if (is_key[i]) { t.key_gas_names.push_back(t.gas_names[i]); }
    }

    // The reference grids; T is low to high and p is high to low
    const int npress = press_ref.n[0];
    const int ntemp  = temp_ref.n[0];
    t.temp_ref_min = temp_ref(0);
    t.temp_ref_max = temp_ref(ntemp-1);
    const RealT press_ref_min = press_ref(npress-1);
    const RealT press_ref_max = press_ref(0);
    t.press_ref_log_delta = (std::log(press_ref_min) - std::log(press_ref_max)) / (npress-1);
    t.temp_ref_delta      = (t.temp_ref_max - t.temp_ref_min) / (ntemp-1);
    t.press_ref_trop_log  = std::log(press_ref_trop);

    t.neta        = kmajor.n[1];
    t.npres       = kmajor.n[2] - 1;
    t.ntemp       = kmajor.n[3];

    if (lw) {
        // Planck function tables
        const auto totplnk     = read_array<RealT, 2>(f, "totplnk", file);
        const auto planck_frac = read_array<RealT, 4>(f, "plank_fraction", file);
        t.totplnk_delta = (t.temp_ref_max - t.temp_ref_min) / (totplnk.n[0]-1);
        t.nPlanckTemp   = totplnk.n[0];
        to_device(t.planck_frac, planck_frac);
        to_device(t.totplnk    , totplnk);
    } else {
        // Solar source; newer files have its quiet-sun baseline, which is what RRTMGP reads
        const std::string src_name = f.has_var("solar_source") ? "solar_source" : "solar_source_quiet";
        to_device(t.solar_src, read_array<RealT, 1>(f, src_name, file));
        if (t.solar_src.extent(0) != t.ngpt) {
            amrex::Abort("rrtmgp: " + src_name + " in " + file + " has the wrong size");
        }
        t.totplnk_delta = 0.;
        t.nPlanckTemp   = 0;

        // Rayleigh scattering, lower and upper atmosphere combined as in init_abs_coeffs
        if (f.has_var("rayl_lower") != f.has_var("rayl_upper")) {
            amrex::Abort("rrtmgp: rayl_lower and rayl_upper must both be in " + file + " or neither");
        }
        if (f.has_var("rayl_lower")) {
            const auto rayl_lower = read_array<RealT, 3>(f, "rayl_lower", file);
            const auto rayl_upper = read_array<RealT, 3>(f, "rayl_upper", file);
            auto krayl = make_host<RealT, 4>({rayl_lower.n[0], rayl_lower.n[1], rayl_lower.n[2], 2});
            for (int k = 0; k < rayl_lower.n[2]; ++k) {
                for (int j = 0; j < rayl_lower.n[1]; ++j) {
                    for (int i = 0; i < rayl_lower.n[0]; ++i) {
                        krayl(i,j,k,0) = rayl_lower(i,j,k);
                        krayl(i,j,k,1) = rayl_upper(i,j,k);
                    }
                }
            }
            to_device(t.krayl, krayl);
        }
    }

    to_device(t.band_lims_gpoint, band2gpt);
    to_device(t.gpoint_bands    , gpt2band);
    to_device(t.flavor          , flavor);
    to_device(t.gpoint_flavor   , gpoint_flavor);
    to_device(t.temp_ref        , temp_ref);
    to_device(t.vmr_ref         , vmr_ref_red);
    to_device(t.kmajor          , kmajor);
    to_device(t.band_lims_wvn   , band_lims_wvn);

    // log(press_ref) on the device, as RRTMGP computes it there
    to_device(t.press_ref_log, press_ref);
    auto const p_log = t.press_ref_log.writable_array();
    amrex::ParallelFor(npress, [=] AMREX_GPU_DEVICE (int i) noexcept
    {
        p_log(i) = std::log(p_log(i));
    });
    amrex::Gpu::streamSynchronize();
}

// The cloud optics lookup tables, as load_cld_lutcoeff with CloudOpticsK::load
void
load_cloud_optics (RadTables<RealT>& t, std::string const& file)
{
    auto f = ncutils::NCFile::open(file);

    const RealT radliq_lwr = read_scalar(f, "radliq_lwr", file);
    const RealT radliq_upr = read_scalar(f, "radliq_upr", file);
    const RealT radice_lwr = read_scalar(f, "radice_lwr", file);
    const RealT radice_upr = read_scalar(f, "radice_upr", file);

    const auto lut_extliq = read_array<RealT, 2>(f, "lut_extliq", file);
    const auto lut_ssaliq = read_array<RealT, 2>(f, "lut_ssaliq", file);
    const auto lut_asyliq = read_array<RealT, 2>(f, "lut_asyliq", file);
    const auto lut_extice = read_array<RealT, 3>(f, "lut_extice", file);
    const auto lut_ssaice = read_array<RealT, 3>(f, "lut_ssaice", file);
    const auto lut_asyice = read_array<RealT, 3>(f, "lut_asyice", file);

    const int nsize_liq = lut_extliq.n[0];
    const int nsize_ice = lut_extice.n[0];
    const int nbnd      = lut_extliq.n[1];
    const int nrghice   = lut_extice.n[2];
    if (nbnd != t.nband) {
        amrex::Abort("rrtmgp: the LW cloud optics and k-distribution have different bands");
    }
    if (lut_ssaliq.n != lut_extliq.n || lut_asyliq.n != lut_extliq.n ||
        lut_extice.n[1] != nbnd || lut_ssaice.n != lut_extice.n || lut_asyice.n != lut_extice.n) {
        amrex::Abort("rrtmgp: inconsistently sized lookup tables in " + file);
    }
    // ERF's LW cloud optics uses ice roughness 2
    if (nrghice < 2) {
        amrex::Abort("rrtmgp: " + file + " has no ice roughness 2");
    }

    t.icergh        = 2;
    t.liq_nsteps    = nsize_liq;
    t.ice_nsteps    = nsize_ice;
    t.liq_step_size = (radliq_upr - radliq_lwr) / (nsize_liq-1.);
    t.ice_step_size = (radice_upr - radice_lwr) / (nsize_ice-1.);
    t.radliq_lwr    = radliq_lwr;
    t.radliq_upr    = radliq_upr;
    t.radice_lwr    = radice_lwr;
    t.radice_upr    = radice_upr;
    to_device(t.lut_extliq, lut_extliq);
    to_device(t.lut_ssaliq, lut_ssaliq);
    to_device(t.lut_asyliq, lut_asyliq);
    to_device(t.lut_extice, lut_extice);
    to_device(t.lut_ssaice, lut_ssaice);
    to_device(t.lut_asyice, lut_asyice);
}

template <typename T, int N>
void
diff_table (std::vector<std::string>& diffs, std::string const& name,
            DeviceArray<T, N> const& a, DeviceArray<T, N> const& b)
{
    if (a.extents() != b.extents() || a.host_bytes() != b.host_bytes()) { diffs.push_back(name); }
}

template <typename T>
void
diff_value (std::vector<std::string>& diffs, std::string const& name, T const& a, T const& b)
{
    if (!(a == b)) { diffs.push_back(name); }
}

} // namespace

std::unique_ptr<RadTables<RealT>>
load_tables (std::string const& kdist_file, std::string const& cloud_file,
             std::vector<std::string> const& available_gases, bool lw)
{
    auto t = std::make_unique<RadTables<RealT>>();
    load_gas_optics(*t, kdist_file, available_gases, lw);
    load_cloud_optics(*t, cloud_file);
    order_by_gpoint(*t);
    index_minors_by_gpoint(*t);
    return t;
}

std::vector<std::string>
diff_tables (RadTables<RealT> const& a, RadTables<RealT> const& b)
{
    std::vector<std::string> d;
#define ERF_DIFF_VALUE(x) diff_value(d, #x, a.x, b.x)
#define ERF_DIFF_TABLE(x) diff_table(d, #x, a.x, b.x)
    ERF_DIFF_VALUE(nband);
    ERF_DIFF_VALUE(ngpt);
    ERF_DIFF_VALUE(ngas);
    ERF_DIFF_VALUE(nflav);
    ERF_DIFF_VALUE(neta);
    ERF_DIFF_VALUE(npres);
    ERF_DIFF_VALUE(ntemp);
    ERF_DIFF_VALUE(nPlanckTemp);
    ERF_DIFF_VALUE(gas_names);
    ERF_DIFF_VALUE(key_gas_names);
    ERF_DIFF_VALUE(temp_ref_min);
    ERF_DIFF_VALUE(temp_ref_max);
    ERF_DIFF_VALUE(temp_ref_delta);
    ERF_DIFF_VALUE(press_ref_log_delta);
    ERF_DIFF_VALUE(press_ref_trop_log);
    ERF_DIFF_VALUE(totplnk_delta);
    ERF_DIFF_TABLE(band_lims_gpoint);
    ERF_DIFF_TABLE(gpoint_bands);
    ERF_DIFF_TABLE(flavor);
    ERF_DIFF_TABLE(gpoint_flavor);
    ERF_DIFF_TABLE(press_ref_log);
    ERF_DIFF_TABLE(temp_ref);
    ERF_DIFF_TABLE(vmr_ref);
    ERF_DIFF_TABLE(kmajor);
    ERF_DIFF_TABLE(planck_frac);
    ERF_DIFF_TABLE(totplnk);
    ERF_DIFF_TABLE(krayl);
    ERF_DIFF_TABLE(solar_src);
    ERF_DIFF_TABLE(band_lims_wvn);
    for (int i = 0; i < 2; ++i) {
        ERF_DIFF_TABLE(minor[i].kminor);
        ERF_DIFF_TABLE(minor[i].minor_limits_gpt);
        ERF_DIFF_TABLE(minor[i].minor_scales_with_density);
        ERF_DIFF_TABLE(minor[i].scale_by_complement);
        ERF_DIFF_TABLE(minor[i].idx_minor);
        ERF_DIFF_TABLE(minor[i].idx_minor_scaling);
        ERF_DIFF_TABLE(minor[i].kminor_start);
    }
    ERF_DIFF_VALUE(grav);
    ERF_DIFF_VALUE(m_dry);
    ERF_DIFF_VALUE(m_h2o);
    ERF_DIFF_VALUE(avogad);
    ERF_DIFF_VALUE(liq_nsteps);
    ERF_DIFF_VALUE(ice_nsteps);
    ERF_DIFF_VALUE(icergh);
    ERF_DIFF_VALUE(liq_step_size);
    ERF_DIFF_VALUE(ice_step_size);
    ERF_DIFF_VALUE(radliq_lwr);
    ERF_DIFF_VALUE(radliq_upr);
    ERF_DIFF_VALUE(radice_lwr);
    ERF_DIFF_VALUE(radice_upr);
    ERF_DIFF_TABLE(lut_extliq);
    ERF_DIFF_TABLE(lut_ssaliq);
    ERF_DIFF_TABLE(lut_asyliq);
    ERF_DIFF_TABLE(lut_extice);
    ERF_DIFF_TABLE(lut_ssaice);
    ERF_DIFF_TABLE(lut_asyice);
#undef ERF_DIFF_VALUE
#undef ERF_DIFF_TABLE
    return d;
}

} // namespace rrtmgp::amrex_port
