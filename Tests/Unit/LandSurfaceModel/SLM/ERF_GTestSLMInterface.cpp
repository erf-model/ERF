#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <AMReX_RealBox.H>
#include <AMReX_Reduce.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>

#include <gtest/gtest.h>

#include "ERF_LandSurface.H"
#include "../../ERF_GTestTempDir.H"
#include "ERF_SLM.H"

namespace {

amrex::MultiFab* get_slm_data (LandSurface& land_surface, const int lev,
                               const char* name)
{
    return land_surface.Get_Data_Ptr(lev, land_surface.Get_DataIdx(lev, name));
}

/**
 * Sets a horizontal surface-temperature gradient for a test state.
 */
void set_surface_temperature_gradient (LandSurface& land_surface,
                                       const int lev,
                                       const amrex::Real base_temperature)
{
    auto* tsurf = get_slm_data(land_surface, lev, "tsurf");
    for (amrex::MFIter mfi(*tsurf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box box = mfi.validbox();
        auto tsurf_arr = tsurf->array(mfi);
        amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            tsurf_arr(i, j, k) = base_temperature + i + 2.0 * j;
        });
    }
}

/**
 * Marks alternating cells as land and non-land.
 *
 * Note that this (and the other device kernels here) must live outside the
 * test bodies: nvcc rejects extended device lambdas in the protected TestBody
 * member functions that the gtest macros generate.
 */
void set_checkerboard_landmask (amrex::iMultiFab& landmask)
{
    for (amrex::MFIter mfi(landmask, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        auto mask = landmask.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            mask(i, j, k) = ((i + j) % 2 == 0) ? 1 : 0;
        });
    }
}

/**
 * Fills a vegetation and soil type pair with ramps of categories
 * 1, 4, 7, 10, ... in x (vegetation) and in y (soil).
 */
void set_category_ramps (amrex::MultiFab& veg, amrex::MultiFab& soil)
{
    for (amrex::MFIter mfi(veg); mfi.isValid(); ++mfi) {
        const amrex::Box box = mfi.validbox();
        auto veg_arr  = veg.array(mfi);
        auto soil_arr = soil.array(mfi);
        amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            veg_arr (i, j, k) = amrex::Real(1 + 3*i);
            soil_arr(i, j, k) = amrex::Real(1 + 3*j);
        });
    }
}

/**
 * Returns how many non-land cells of a mask hold a flux other than lsm_undefined,
 * i.e. how many of them SLM wrote to.
 */
int count_written_non_land_cells (const amrex::MultiFab& flux_mf,
                                  const amrex::iMultiFab& landmask)
{
    amrex::ReduceOps<amrex::ReduceOpSum> reduce_op;
    amrex::ReduceData<int> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (amrex::MFIter mfi(flux_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.validbox();
        const auto flux = flux_mf.const_array(mfi);
        const auto mask = landmask.const_array(mfi);
        reduce_op.eval(bx, reduce_data,
                       [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple {
            return (mask(i, j, k) == 0 && flux(i, j, k) != lsm_undefined) ? 1 : 0;
        });
    }

    int count = amrex::get<0>(reduce_data.value());
    amrex::ParallelDescriptor::ReduceIntSum(count);
    return count;
}

struct SLMTestState {
    amrex::Box domain;
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
    amrex::Geometry geom;
    amrex::MultiFab cons;
    amrex::MultiFab uvel;
    amrex::MultiFab vvel;

    explicit SLMTestState (const amrex::Box& test_domain = amrex::Box(
        amrex::IntVect(AMREX_D_DECL(0, 0, 0)),
        amrex::IntVect(AMREX_D_DECL(1, 1, 7))))
        : domain(test_domain),
          ba(domain),
          dm(ba),
          geom(make_geometry(domain)),
          cons(ba, dm, 8, amrex::IntVect(0)),
          uvel(amrex::BoxArray(amrex::convert(domain, amrex::IntVect(1, 0, 0))),
               dm,
               1, amrex::IntVect(0)),
          vvel(amrex::BoxArray(amrex::convert(domain, amrex::IntVect(0, 1, 0))),
               dm,
               1, amrex::IntVect(0))
    {
        cons.setVal(0.0);
        uvel.setVal(0.0);
        vvel.setVal(0.0);
    }

    static amrex::Geometry make_geometry (const amrex::Box& box)
    {
        amrex::RealBox real_box({AMREX_D_DECL(0.0, 0.0, 0.0)},
                                 {AMREX_D_DECL(2.0, 2.0, 8.0)});
        std::array<int, AMREX_SPACEDIM> is_periodic{};
        return amrex::Geometry(box, &real_box, 0, is_periodic.data());
    }
};

/**
 * Points SLM at the Noah-MP table for the lifetime of the object, which initialization from
 * WRFInput or metgrid requires, and removes the settings afterwards.
 */
class ScopedSLMParameterFile
{
public:
    ScopedSLMParameterFile ()
    {
        const std::filesystem::path table =
            std::filesystem::path(__FILE__).parent_path() / ".." / ".." / ".." / ".." /
            "Submodules" / "Noah-MP" / "parameters" / "NoahmpTable.TBL";
        amrex::ParmParse pp("slm");
        pp.add("use_parameter_file", true);
        pp.add("parameter_file", table.lexically_normal().string());
    }

    ~ScopedSLMParameterFile ()
    {
        amrex::ParmParse pp("slm");
        pp.remove("use_parameter_file");
        pp.remove("parameter_file");
    }
};

/**
 * Makes amrex::Abort throw amrex::RuntimeError for the life of the object.
 */
class ScopedThrowOnAbort
{
public:
    ScopedThrowOnAbort () : m_saved(amrex::system::throw_exception)
    {
        amrex::system::throw_exception = true;
    }
    ~ScopedThrowOnAbort () { amrex::system::throw_exception = m_saved; }
    ScopedThrowOnAbort (const ScopedThrowOnAbort&) = delete;
    ScopedThrowOnAbort& operator= (const ScopedThrowOnAbort&) = delete;

private:
    bool m_saved;
};

/**
 * Vegetation parameters that init_landtype must take from the MODIS block of NoahmpTable.TBL.
 */
struct ExpectedLandParams {
    int landtype;
    amrex::Real ztop;
    amrex::Real z0;
    amrex::Real khai_l;
    amrex::Real rc_min;
    amrex::Real rgl;
    amrex::Real hs_rc;
    int vegetype;
};

const std::vector<ExpectedLandParams>& expected_land_params ()
{
    static const std::vector<ExpectedLandParams> params{
        { 1, 20.0, 1.09,  0.010, 125.0,  30.0, 47.35, 1},
        { 2, 20.0, 1.10,  0.010, 150.0,  30.0, 41.69, 1},
        { 3, 18.0, 0.85,  0.010, 150.0,  30.0, 47.35, 1},
        { 4, 16.0, 0.80,  0.250, 100.0,  30.0, 54.53, 1},
        { 5, 16.0, 0.80,  0.250, 125.0,  30.0, 51.93, 1},
        { 6,  1.1, 0.20,  0.010, 300.0, 100.0, 42.00, 1},
        { 7,  1.1, 0.06,  0.010, 170.0, 100.0, 39.18, 1},
        { 8, 13.0, 0.60,  0.010, 300.0, 100.0, 42.00, 1},
        { 9, 10.0, 0.50,  0.010,  70.0,  65.0, 54.53, 1},
        {10,  1.0, 0.12, -0.300,  40.0, 100.0, 36.35, 1},
        {11,  5.0, 0.30, -0.025,  70.0,  65.0, 55.97, 1},
        {12,  2.0, 0.15, -0.300,  40.0, 100.0, 36.25, 1},
        {13, 10.0, 1.00, -0.300,   0.0,   0.0,  0.0,  0},
        {14,  1.5, 0.14, -0.300,  40.0, 100.0, 36.25, 1},
        {18,  4.0, 0.30,  0.250, 150.0, 100.0, 42.00, 1},
        {19,  2.0, 0.20,  0.250, 150.0, 100.0, 42.00, 1},
        {20,  0.5, 0.03,  0.250, 200.0, 100.0, 42.00, 1}};
    return params;
}

/**
 * Reads a 2D field that SLM wrote to a checkpoint and returns its minimum and maximum.
 */
std::pair<amrex::Real, amrex::Real>
read_checkpoint_range (const std::filesystem::path& checkpoint, const int lev,
                       const std::string& name)
{
    amrex::MultiFab mf;
    // VisMF only splits paths on '/', so avoid the backslashes std::filesystem uses on Windows
    amrex::VisMF::Read(mf, (checkpoint / ("Level_" + std::to_string(lev)) /
                            ("SLM_" + name)).generic_string());
    return {mf.min(0), mf.max(0)};
}

/**
 * Returns the value of an SLM field at one cell, from whichever rank owns it. The cell may
 * be in a z ghost layer, as the surface plane k = 0 is.
 */
amrex::Real value_at (const amrex::MultiFab& mf, const amrex::IntVect& iv)
{
    amrex::Real v = std::numeric_limits<amrex::Real>::lowest();
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        if (amrex::grow(mfi.validbox(), 2, mf.nGrow(2)).contains(iv)) {
            amrex::FArrayBox fab(amrex::Box(iv, iv), 1, amrex::The_Pinned_Arena());
            fab.copy<amrex::RunOn::Device>(mf[mfi], amrex::Box(iv, iv), 0, amrex::Box(iv, iv), 0, 1);
            amrex::Gpu::streamSynchronize();
            v = fab(iv);
        }
    }
    amrex::ParallelDescriptor::ReduceRealMax(v);
    return v;
}

void configure_slm_parameters ()
{
    amrex::ParmParse pp("slm");
    pp.add("nsoil", 7);
    pp.addarr("soil_dz", std::vector<amrex::Real>{
        amrex::Real(0.1), amrex::Real(0.2), amrex::Real(0.3),
        amrex::Real(0.4), amrex::Real(0.5), amrex::Real(0.6),
        amrex::Real(0.7)});
    pp.add("landtype0", 10);
    pp.add("LAI0", amrex::Real(2.0));
    pp.add("clay0", amrex::Real(13.0));
    pp.add("sand0", amrex::Real(17.0));
    pp.addarr("sw0", std::vector<amrex::Real>{
        amrex::Real(0.60), amrex::Real(0.61), amrex::Real(0.62),
        amrex::Real(0.63), amrex::Real(0.64), amrex::Real(0.65),
        amrex::Real(0.66)});
    pp.addarr("st0", std::vector<amrex::Real>{
        amrex::Real(300.15), amrex::Real(300.14), amrex::Real(300.13),
        amrex::Real(300.12), amrex::Real(300.11), amrex::Real(300.10),
        amrex::Real(300.09)});
    pp.addarr("relax_hgt", std::vector<amrex::Real>{
        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0),
        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0),
        amrex::Real(1.0)});
}

/**
 * Sets one cell of an SLM field (all ranks call it; the rank that owns the cell sets it).
 */
void set_cell_value (amrex::MultiFab& mf, const amrex::IntVect& iv, const amrex::Real value)
{
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        if (!mfi.validbox().contains(iv)) { continue; }
        auto arr = mf.array(mfi);
        amrex::ParallelFor(amrex::Box(iv, iv), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            arr(i, j, k) = value;
        });
    }
}

amrex::BoxArray make_surface_box_array (const amrex::BoxArray& soil_boxes)
{
    amrex::BoxList surface_boxes = soil_boxes.boxList();
    for (auto& box : surface_boxes) {
        box.setRange(2, 0);
    }
    return amrex::BoxArray(std::move(surface_boxes));
}

struct SyntheticRadiationResult {
    amrex::Real soil_temperature;
    amrex::Real surface_temperature;
    std::array<amrex::Real, 6> radiation_fields;
};

SyntheticRadiationResult run_synthetic_radiation_case (
    SolverChoice& solver_choice,
    const std::array<amrex::Real, 6>& radiation)
{
    SLMTestState state;
    LandSurface land_surface;
    land_surface.ReSize(1);
    land_surface.SetModel<SLM>();
    land_surface.Define(0, solver_choice);

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    amrex::Vector<amrex::BCRec> domain_bcs_type;
    amrex::IntVect ref_ratio(1);
    amrex::Vector<amrex::Vector<std::string>> nc_init_file;
    land_surface.Init(0, state.cons, state.uvel, state.vvel,
                      state.geom, state.geom, domain_bcs_type, ref_ratio,
                      amrex::Real(1.0), z_phys_nd, nc_init_file);
    state.cons.setVal(1.0);
    state.cons.setVal(amrex::Real(1.0), Rho_comp, 1);
    state.cons.setVal(amrex::Real(300.0), RhoTheta_comp, 1);
    state.cons.setVal(amrex::Real(0.01), RhoQ1_comp, 1);
    state.uvel.setVal(0.1);
    state.vvel.setVal(0.1);

    const auto lsm_box = get_slm_data(land_surface, 0, "tsurf")->boxArray();
    const auto lsm_dm = get_slm_data(land_surface, 0, "tsurf")->DistributionMap();
    const auto surface_box = make_surface_box_array(lsm_box);

    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> sst(1);
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> landmask(1);
    sst[0].resize(1);
    landmask[0].resize(1);
    sst[0][0] = std::make_unique<amrex::MultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    landmask[0][0] = std::make_unique<amrex::iMultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    sst[0][0]->setVal(301.0);
    landmask[0][0]->setVal(1);

    amrex::MultiFab precip(surface_box, lsm_dm, 1, amrex::IntVect(0));
    precip.setVal(0.0);

    get_slm_data(land_surface, 0, "SW_dw_dir_vis")->setVal(radiation[0]);
    get_slm_data(land_surface, 0, "SW_dw_dir_nir")->setVal(radiation[1]);
    get_slm_data(land_surface, 0, "SW_dw_dif_vis")->setVal(radiation[2]);
    get_slm_data(land_surface, 0, "SW_dw_dif_nir")->setVal(radiation[3]);
    get_slm_data(land_surface, 0, "LW_dw")->setVal(radiation[4]);
    get_slm_data(land_surface, 0, "cos_zenith")->setVal(radiation[5]);

    land_surface.Update_Lsm_Vars_Lev(0, state.cons, state.uvel, state.vvel);
    land_surface.set_LSM_terrain_inputs(0, sst, landmask);
    land_surface.set_LSM_precip_input(0, &precip);
    land_surface.Advance(0, amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.0));

    return {
        get_slm_data(land_surface, 0, "tsoil")->max(0),
        get_slm_data(land_surface, 0, "tsurf")->max(0),
        {
            get_slm_data(land_surface, 0, "SW_dw_dir_vis")->max(0),
            get_slm_data(land_surface, 0, "SW_dw_dir_nir")->max(0),
            get_slm_data(land_surface, 0, "SW_dw_dif_vis")->max(0),
            get_slm_data(land_surface, 0, "SW_dw_dif_nir")->max(0),
            get_slm_data(land_surface, 0, "LW_dw")->max(0),
            get_slm_data(land_surface, 0, "cos_zenith")->max(0)}};
}

void set_synthetic_reference_atmosphere (
    LandSurface& land_surface,
    const amrex::Real pressure_mb,
    const amrex::Real temperature_k,
    const amrex::Real humidity_g_per_kg,
    const amrex::Real u_velocity,
    const amrex::Real v_velocity)
{
    // Values and units follow the first row of sndref:
    // pressure [mb], temperature [K], q [g/kg], and wind [m/s].
    get_slm_data(land_surface, 0, "ref_t")->setVal(temperature_k);
    get_slm_data(land_surface, 0, "ref_q")->setVal(humidity_g_per_kg / 1000.0);
    get_slm_data(land_surface, 0, "ref_p")->setVal(pressure_mb);
    get_slm_data(land_surface, 0, "ref_d")->setVal(
        pressure_mb * 100.0 / (amrex::Real(287.0) * temperature_k));
    get_slm_data(land_surface, 0, "ref_u")->setVal(u_velocity);
    get_slm_data(land_surface, 0, "ref_v")->setVal(v_velocity);
}

class SLMInterfaceTest : public ::testing::Test {
protected:
    static amrex::Vector<amrex::BCRec> make_domain_bcs_type ()
    {
        const amrex::BCRec interior_bc(
            AMREX_D_DECL(amrex::BCType::int_dir, amrex::BCType::int_dir,
                         amrex::BCType::int_dir),
            AMREX_D_DECL(amrex::BCType::int_dir, amrex::BCType::int_dir,
                         amrex::BCType::int_dir));
        return amrex::Vector<amrex::BCRec>(AMREX_SPACEDIM + NBCVAR_max,
                                           interior_bc);
    }

    static void SetUpTestSuite ()
    {
        configure_slm_parameters();
    }

    void SetUp () override
    {
        state = std::make_unique<SLMTestState>();
        solver_choice = SolverChoice{};
        solver_choice.terrain_type = TerrainType::None;
        solver_choice.init_type = InitType::Input_Sounding;

        land_surface.ReSize(1);
        land_surface.SetModel<SLM>();
        land_surface.Define(0, solver_choice);

        std::unique_ptr<amrex::MultiFab> z_phys_nd;
        amrex::Vector<amrex::BCRec> domain_bcs_type = make_domain_bcs_type();
        amrex::IntVect ref_ratio(1);
        amrex::Vector<amrex::Vector<std::string>> nc_init_file;
        land_surface.Init(0, state->cons, state->uvel, state->vvel,
                          state->geom, state->geom, domain_bcs_type, ref_ratio,
                          amrex::Real(1.0), z_phys_nd, nc_init_file);

        // Use a physically valid synthetic atmospheric state.  Setting every
        // conservative component to one produces an approximately 1 K
        // atmosphere and violates the saturation-pressure routine's range.
        state->cons.setVal(1.0);
        state->cons.setVal(amrex::Real(1.0), Rho_comp, 1);
        state->cons.setVal(amrex::Real(300.0), RhoTheta_comp, 1);
        state->cons.setVal(amrex::Real(0.01), RhoQ1_comp, 1);
        state->uvel.setVal(0.1);
        state->vvel.setVal(0.1);
    }

    void initialize_multilevel (const int nlevels,
                                const InitType init_type = InitType::Input_Sounding)
    {
        solver_choice.init_type = init_type;
        multilevel_states.clear();
        multilevel_states.reserve(nlevels);

        for (int lev = 0; lev < nlevels; ++lev) {
            const int xy_hi = (1 << (lev + 1)) - 1;
            const amrex::Box level_box(
                amrex::IntVect(AMREX_D_DECL(0, 0, 0)),
                amrex::IntVect(AMREX_D_DECL(xy_hi, xy_hi, 7)));
            multilevel_states.push_back(std::make_unique<SLMTestState>(level_box));
        }

        land_surface.ReSize(nlevels);
        land_surface.SetModel<SLM>();
        for (int lev = 0; lev < nlevels; ++lev) {
            land_surface.Define(lev, solver_choice);
        }

        for (int lev = 0; lev < nlevels; ++lev) {
            std::unique_ptr<amrex::MultiFab> z_phys_nd;
            amrex::Vector<amrex::BCRec> domain_bcs_type = make_domain_bcs_type();
            amrex::IntVect ref_ratio = (lev == 0) ? amrex::IntVect(1) : amrex::IntVect(2);
            amrex::Vector<amrex::Vector<std::string>> nc_init_file;
            land_surface.Init(lev, multilevel_states[lev]->cons,
                              multilevel_states[lev]->uvel,
                              multilevel_states[lev]->vvel,
                              multilevel_states[lev]->geom,
                              multilevel_states[0]->geom,
                              domain_bcs_type, ref_ratio, amrex::Real(1.0),
                              z_phys_nd, nc_init_file);
        }
    }

    void seed_transfer_state (const int lev,
                              const amrex::Real tsurf,
                              const amrex::Real soil_temperature,
                              const amrex::Real soil_moisture,
                              const amrex::Real flux)
    {
        get_slm_data(land_surface, lev, "tsurf")->setVal(tsurf);
        get_slm_data(land_surface, lev, "tsoil")->setVal(soil_temperature);
        get_slm_data(land_surface, lev, "wsoil")->setVal(soil_moisture);
        get_slm_data(land_surface, lev, "vegtype")->setVal(10.0);
        get_slm_data(land_surface, lev, "soiltype")->setVal(1.0);
        get_slm_data(land_surface, lev, "lai")->setVal(2.0);
        get_slm_data(land_surface, lev, "veg_frac")->setVal(1.0);
        get_slm_data(land_surface, lev, "veg_frac_min")->setVal(0.0);
        get_slm_data(land_surface, lev, "veg_frac_max")->setVal(0.0);
        for (int var = 0; var < land_surface.Get_Flux_Size(); ++var) {
            land_surface.Get_Flux_Ptr(lev, var)->setVal(flux);
        }
    }

    amrex::Real surface_temperature_at (const int lev,
                                        const amrex::IntVect& iv)
    {
        auto* tsurf = get_slm_data(land_surface, lev, "tsurf");
        for (amrex::MFIter mfi(*tsurf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            if (mfi.validbox().contains(iv)) {
                return tsurf->const_array(mfi)(iv[0], iv[1], iv[2]);
            }
        }
        return amrex::Real(-1.0);
    }

    std::unique_ptr<SLMTestState> state;
    std::vector<std::unique_ptr<SLMTestState>> multilevel_states;
    SolverChoice solver_choice;
    LandSurface land_surface;
};

void advance_land_level (LandSurface& land_surface, SLMTestState& state, int nsteps,
                         amrex::Real time_offset = amrex::Real(0.0),
                         int terrain_landmask = 1,
                         const amrex::MultiFab* latitude = nullptr,
                         amrex::Real start_time = amrex::Real(0.0));
void set_level_atmosphere (SLMTestState& state);

TEST_F(SLMInterfaceTest, ExposesCurrentStateAndFluxContract)
{
    const std::vector<std::string> expected_data_names{
        "tsurf", "ustar", "tstar", "qstar", "tveg", "mv", "tsoil",
        "wsoil", "sand", "clay", "soil_thickness", "surface_u", "surface_v",
        "surface_vapor", "surface_heat", "precip_soil", "ref_precip",
        "SW_dw_dir_vis", "SW_dw_dir_nir", "SW_dw_dif_vis", "SW_dw_dif_nir",
        "LW_dw", "cos_zenith", "ref_t", "ref_u", "ref_v", "ref_d", "ref_q",
        "ref_p", "node_z", "soilt_nudge", "soilw_nudge", "lai", "vegtype",
        "soiltype", "veg_frac", "veg_frac_min", "veg_frac_max", "emis_sfc",
        "alb_nir_sfc", "alb_vis_sfc", "alb_nir_sfc_diff", "alb_vis_sfc_diff",
        "soil_transp_frac"};
    const std::vector<std::string> expected_flux_names{
        "t_flux", "q_flux", "tau13", "tau23", "olen"};

    ASSERT_EQ(land_surface.Get_Data_Size(), static_cast<int>(expected_data_names.size()));
    ASSERT_EQ(land_surface.Get_Flux_Size(), static_cast<int>(expected_flux_names.size()));

    for (int var = 0; var < land_surface.Get_Data_Size(); ++var) {
        EXPECT_EQ(land_surface.Get_DataName(var), expected_data_names[var]);
        std::string name = expected_data_names[var];
        EXPECT_EQ(land_surface.Get_DataIdx(0, name), var);
        EXPECT_NE(land_surface.Get_Data_Ptr(0, var), nullptr);
    }

    for (int var = 0; var < land_surface.Get_Flux_Size(); ++var) {
        EXPECT_EQ(land_surface.Get_FluxName(var), expected_flux_names[var]);
        std::string name = expected_flux_names[var];
        EXPECT_EQ(land_surface.Get_FluxIdx(0, name), var);
        EXPECT_NE(land_surface.Get_Flux_Ptr(0, var), nullptr);
    }
}

TEST_F(SLMInterfaceTest, PreservesSoilGeometryAndFieldLocations)
{
    const amrex::Box expected_soil_box(
        amrex::IntVect(AMREX_D_DECL(0, 0, -7)),
        amrex::IntVect(AMREX_D_DECL(1, 1, -1)));
    const amrex::Box expected_flux_box(
        amrex::IntVect(AMREX_D_DECL(0, 0, 0)),
        amrex::IntVect(AMREX_D_DECL(1, 1, 0)));

    const auto* soil_temperature = get_slm_data(land_surface, 0, "tsoil");
    const auto* surface_temperature = get_slm_data(land_surface, 0, "tsurf");
    const auto* soil_flux = land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::t_flux);
    const auto* obukhov_length = land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::olen);

    ASSERT_NE(soil_temperature, nullptr);
    ASSERT_NE(surface_temperature, nullptr);
    ASSERT_NE(soil_flux, nullptr);
    ASSERT_NE(obukhov_length, nullptr);

    EXPECT_EQ(soil_temperature->boxArray()[0], expected_soil_box);
    EXPECT_EQ(surface_temperature->boxArray()[0], expected_soil_box);
    EXPECT_EQ(soil_flux->boxArray()[0], expected_flux_box);
    EXPECT_EQ(obukhov_length->boxArray()[0], expected_flux_box);
    EXPECT_EQ(land_surface.Get_Lsm_Geom(0).Domain(), expected_soil_box);
}

TEST_F(SLMInterfaceTest, InitializesConfiguredSoilAndSurfaceFields)
{
    const auto* soil_temperature = get_slm_data(land_surface, 0, "tsoil");
    const auto* soil_moisture = get_slm_data(land_surface, 0, "wsoil");
    const auto* soil_depth = get_slm_data(land_surface, 0, "soil_thickness");
    const auto* node_z = get_slm_data(land_surface, 0, "node_z");
    const auto* sand = get_slm_data(land_surface, 0, "sand");
    const auto* clay = get_slm_data(land_surface, 0, "clay");
    const auto* tsurf = get_slm_data(land_surface, 0, "tsurf");
    const auto* lai = get_slm_data(land_surface, 0, "lai");
    const auto* vegtype = get_slm_data(land_surface, 0, "vegtype");
    const auto* veg_frac = get_slm_data(land_surface, 0, "veg_frac");
    const auto* veg_frac_min = get_slm_data(land_surface, 0, "veg_frac_min");
    const auto* veg_frac_max = get_slm_data(land_surface, 0, "veg_frac_max");
    const auto* emissivity = get_slm_data(land_surface, 0, "emis_sfc");
    const auto* albedo_nir = get_slm_data(land_surface, 0, "alb_nir_sfc");
    const auto* albedo_vis = get_slm_data(land_surface, 0, "alb_vis_sfc");
    const auto* albedo_nir_diff = get_slm_data(land_surface, 0, "alb_nir_sfc_diff");
    const auto* albedo_vis_diff = get_slm_data(land_surface, 0, "alb_vis_sfc_diff");
    const auto* olen = land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::olen);

    ASSERT_NE(soil_temperature, nullptr);
    ASSERT_NE(soil_moisture, nullptr);
    ASSERT_NE(soil_depth, nullptr);
    ASSERT_NE(node_z, nullptr);
    ASSERT_NE(sand, nullptr);
    ASSERT_NE(clay, nullptr);
    ASSERT_NE(tsurf, nullptr);
    ASSERT_NE(lai, nullptr);
    ASSERT_NE(vegtype, nullptr);
    ASSERT_NE(veg_frac, nullptr);
    ASSERT_NE(veg_frac_min, nullptr);
    ASSERT_NE(veg_frac_max, nullptr);
    ASSERT_NE(emissivity, nullptr);
    ASSERT_NE(albedo_nir, nullptr);
    ASSERT_NE(albedo_vis, nullptr);
    ASSERT_NE(albedo_nir_diff, nullptr);
    ASSERT_NE(albedo_vis_diff, nullptr);
    ASSERT_NE(olen, nullptr);

    {
        amrex::MFIter mfi(*soil_temperature, amrex::TilingIfNotGPU());
        ASSERT_TRUE(mfi.isValid());
        const auto& fab = (*soil_temperature)[mfi];
        const auto soil_temperature_arr = soil_temperature->const_array(mfi);
        const auto soil_moisture_arr = soil_moisture->const_array(mfi);
        const auto soil_depth_arr = soil_depth->const_array(mfi);
        const auto node_z_arr = node_z->const_array(mfi);
        const auto sand_arr = sand->const_array(mfi);
        const auto clay_arr = clay->const_array(mfi);
        const auto tsurf_arr = tsurf->const_array(mfi);
        const auto lai_arr = lai->const_array(mfi);
        const auto vegtype_arr = vegtype->const_array(mfi);
        const auto veg_frac_arr = veg_frac->const_array(mfi);
        const auto veg_frac_min_arr = veg_frac_min->const_array(mfi);
        const auto veg_frac_max_arr = veg_frac_max->const_array(mfi);
        const auto emissivity_arr = emissivity->const_array(mfi);
        const auto albedo_nir_arr = albedo_nir->const_array(mfi);
        const auto albedo_vis_arr = albedo_vis->const_array(mfi);
        const auto albedo_nir_diff_arr = albedo_nir_diff->const_array(mfi);
        const auto albedo_vis_diff_arr = albedo_vis_diff->const_array(mfi);
        const auto olen_arr = olen->const_array(mfi);

    ASSERT_TRUE(fab.box().contains(amrex::IntVect(AMREX_D_DECL(0, 0, -1))));
    for (int layer = 0; layer < 7; ++layer) {
        const int k = -1 - layer;
        EXPECT_NEAR(soil_temperature_arr(0, 0, k),
                    amrex::Real(300.15 - 0.01 * layer), amrex::Real(1.0e-12));
        EXPECT_NEAR(soil_moisture_arr(0, 0, k),
                    amrex::Real(0.60 + 0.01 * layer), amrex::Real(1.0e-12));
        EXPECT_NEAR(soil_depth_arr(0, 0, k),
                    amrex::Real(0.1 + 0.1 * layer), amrex::Real(1.0e-12));
        amrex::Real expected_node_z = amrex::Real(0.5) * (amrex::Real(0.1) + amrex::Real(0.1 * layer));
        for (int previous = 0; previous < layer; ++previous) {
            expected_node_z += amrex::Real(0.1 + 0.1 * previous);
        }
        EXPECT_NEAR(node_z_arr(0, 0, k), expected_node_z, amrex::Real(1.0e-12));
        EXPECT_NEAR(sand_arr(0, 0, k), amrex::Real(17.0), amrex::Real(1.0e-12));
        EXPECT_NEAR(clay_arr(0, 0, k), amrex::Real(13.0), amrex::Real(1.0e-12));
    }
    EXPECT_NEAR(tsurf_arr(0, 0, -1), amrex::Real(300.15), amrex::Real(1.0e-12));
    EXPECT_NEAR(lai_arr(0, 0, -1), amrex::Real(2.0), amrex::Real(1.0e-12));
    EXPECT_EQ(vegtype_arr(0, 0, -1), 10);
    EXPECT_NEAR(veg_frac_arr(0, 0, -1), amrex::Real(1.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(veg_frac_min_arr(0, 0, -1), amrex::Real(0.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(veg_frac_max_arr(0, 0, -1), amrex::Real(0.0), amrex::Real(1.0e-12));
    EXPECT_TRUE(std::isfinite(emissivity_arr(0, 0, -1)));
    EXPECT_TRUE(std::isfinite(albedo_nir_arr(0, 0, -1)));
    EXPECT_TRUE(std::isfinite(albedo_vis_arr(0, 0, -1)));
    EXPECT_TRUE(std::isfinite(albedo_nir_diff_arr(0, 0, -1)));
    EXPECT_TRUE(std::isfinite(albedo_vis_diff_arr(0, 0, -1)));
        EXPECT_EQ(olen_arr(0, 0, 0), amrex::Real(1.0e34));
    }

    for (int var = 0; var < land_surface.Get_Data_Size(); ++var) {
        EXPECT_FALSE(land_surface.Get_Data_Ptr(0, var)->contains_nan());
    }
    for (int var = 0; var < land_surface.Get_Flux_Size(); ++var) {
        EXPECT_FALSE(land_surface.Get_Flux_Ptr(0, var)->contains_nan());
    }
}

TEST_F(SLMInterfaceTest, RadiationExportUsesCurrentSLMFields)
{
    SLM* slm = land_surface.get_model_lev<SLM>(0);
    ASSERT_NE(slm, nullptr);

    const auto& radiation_fields = slm->export_to_RRTMGP();
    ASSERT_EQ(static_cast<int>(radiation_fields.size()), 6);
    EXPECT_EQ(radiation_fields[0], get_slm_data(land_surface, 0, "tsurf"));
    EXPECT_EQ(radiation_fields[1], get_slm_data(land_surface, 0, "emis_sfc"));
    EXPECT_EQ(radiation_fields[2], get_slm_data(land_surface, 0, "alb_vis_sfc"));
    EXPECT_EQ(radiation_fields[3], get_slm_data(land_surface, 0, "alb_nir_sfc"));
    EXPECT_EQ(radiation_fields[4], get_slm_data(land_surface, 0, "alb_vis_sfc_diff"));
    EXPECT_EQ(radiation_fields[5], get_slm_data(land_surface, 0, "alb_nir_sfc_diff"));

    const auto& output_map = slm->get_rad_output_map();
    EXPECT_EQ(output_map.at("cos_zenith_angle"), "cos_zenith");
    EXPECT_EQ(output_map.at("sw_flux_dn_dir_vis"), "SW_dw_dir_vis");
    EXPECT_EQ(output_map.at("sw_flux_dn_dir_nir"), "SW_dw_dir_nir");
    EXPECT_EQ(output_map.at("sw_flux_dn_dif_vis"), "SW_dw_dif_vis");
    EXPECT_EQ(output_map.at("sw_flux_dn_dif_nir"), "SW_dw_dif_nir");
    EXPECT_EQ(output_map.at("lw_flux_dn"), "LW_dw");
}

TEST_F(SLMInterfaceTest, ExposesWRFInputFieldMapping)
{
    const auto& mapping = land_surface.Get_WRFInputNames();
    const std::vector<std::pair<std::string, std::string>> expected{
        {"DZS", "soil_thickness"}, {"ZS", "node_z"},
        {"TSLB", "tsoil"}, {"SMOIS", "wsoil"},
        {"LAI", "lai"}, {"IVGTYP", "vegtype"},
        {"ISLTYP", "soiltype"}, {"TSK", "tsurf"},
        {"VEGFRA", "veg_frac"}, {"SHDMIN", "veg_frac_min"},
        {"SHDMAX", "veg_frac_max"}};

    ASSERT_EQ(mapping.size(), expected.size());
    for (const auto& [wrf_name, slm_name] : expected) {
        ASSERT_NE(mapping.find(wrf_name), mapping.end());
        EXPECT_EQ(mapping.at(wrf_name), slm_name);
    }
}

TEST_F(SLMInterfaceTest, ConsumesSyntheticAtmosphericRadiationFields)
{
    // Representative values based on the CASS radiation fixture:
    // direct SW visible/NIR, diffuse SW visible/NIR, LW, and cos(zenith).
    const std::array<amrex::Real, 6> radiation{
        amrex::Real(250.0), amrex::Real(230.0), amrex::Real(40.0),
        amrex::Real(10.0), amrex::Real(400.0), amrex::Real(0.6)};

    const auto result = run_synthetic_radiation_case(solver_choice, radiation);

    EXPECT_TRUE(std::isfinite(result.soil_temperature));
    EXPECT_TRUE(std::isfinite(result.surface_temperature));
    EXPECT_NEAR(result.radiation_fields[0],
                radiation[0], amrex::Real(1.0e-12));
    EXPECT_NEAR(result.radiation_fields[1],
                radiation[1], amrex::Real(1.0e-12));
    EXPECT_NEAR(result.radiation_fields[2],
                radiation[2], amrex::Real(1.0e-12));
    EXPECT_NEAR(result.radiation_fields[3],
                radiation[3], amrex::Real(1.0e-12));
    EXPECT_NEAR(result.radiation_fields[4],
                radiation[4], amrex::Real(1.0e-12));
    EXPECT_NEAR(result.radiation_fields[5],
                radiation[5], amrex::Real(1.0e-12));
}

TEST_F(SLMInterfaceTest, LongwaveRadiationChangesSLMThermalResponse)
{
    const std::array<amrex::Real, 6> no_longwave{
        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0),
        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
    const std::array<amrex::Real, 6> cass_longwave{
        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0),
        amrex::Real(0.0), amrex::Real(400.0), amrex::Real(0.0)};

    const auto without_longwave =
        run_synthetic_radiation_case(solver_choice, no_longwave);
    const auto with_longwave =
        run_synthetic_radiation_case(solver_choice, cass_longwave);

    EXPECT_TRUE(std::isfinite(without_longwave.soil_temperature));
    EXPECT_TRUE(std::isfinite(with_longwave.soil_temperature));
    EXPECT_GT(std::abs(with_longwave.soil_temperature -
                       without_longwave.soil_temperature),
              amrex::Real(1.0e-10));
}

TEST_F(SLMInterfaceTest, PositiveZenithAngleEnablesShortwaveResponse)
{
    const std::array<amrex::Real, 6> zero_cosine{
        amrex::Real(250.0), amrex::Real(230.0), amrex::Real(40.0),
        amrex::Real(10.0), amrex::Real(400.0), amrex::Real(0.0)};
    const std::array<amrex::Real, 6> positive_cosine{
        amrex::Real(250.0), amrex::Real(230.0), amrex::Real(40.0),
        amrex::Real(10.0), amrex::Real(400.0), amrex::Real(0.6)};

    const auto without_shortwave =
        run_synthetic_radiation_case(solver_choice, zero_cosine);
    const auto with_shortwave =
        run_synthetic_radiation_case(solver_choice, positive_cosine);

    EXPECT_TRUE(std::isfinite(without_shortwave.soil_temperature));
    EXPECT_TRUE(std::isfinite(with_shortwave.soil_temperature));
    EXPECT_GT(std::abs(with_shortwave.soil_temperature -
                       without_shortwave.soil_temperature),
              amrex::Real(1.0e-10));
}

TEST_F(SLMInterfaceTest, AcceptsSyntheticReferenceAtmosphereRow)
{
    // First row of swlw: zero shortwave, 367 W/m2 downwelling longwave,
    // with the reference-input convention cos(zenith) = 1.
    const std::array<amrex::Real, 6> reference_radiation{
        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0),
        amrex::Real(0.0), amrex::Real(367.0), amrex::Real(1.0)};
    get_slm_data(land_surface, 0, "SW_dw_dir_vis")->setVal(reference_radiation[0]);
    get_slm_data(land_surface, 0, "SW_dw_dir_nir")->setVal(reference_radiation[1]);
    get_slm_data(land_surface, 0, "SW_dw_dif_vis")->setVal(reference_radiation[2]);
    get_slm_data(land_surface, 0, "SW_dw_dif_nir")->setVal(reference_radiation[3]);
    get_slm_data(land_surface, 0, "LW_dw")->setVal(reference_radiation[4]);
    get_slm_data(land_surface, 0, "cos_zenith")->setVal(reference_radiation[5]);

    const auto lsm_box = get_slm_data(land_surface, 0, "tsurf")->boxArray();
    const auto lsm_dm = get_slm_data(land_surface, 0, "tsurf")->DistributionMap();
    const auto surface_box = make_surface_box_array(lsm_box);
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> sst(1);
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> landmask(1);
    sst[0].resize(1);
    landmask[0].resize(1);
    sst[0][0] = std::make_unique<amrex::MultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    landmask[0][0] = std::make_unique<amrex::iMultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    sst[0][0]->setVal(292.39);
    landmask[0][0]->setVal(1);
    amrex::MultiFab precip(surface_box, lsm_dm, 1, amrex::IntVect(0));
    precip.setVal(0.0);

    state->cons.setVal(1.0);
    state->cons.setVal(amrex::Real(1.0), Rho_comp, 1);
    state->cons.setVal(amrex::Real(300.0), RhoTheta_comp, 1);
    state->cons.setVal(amrex::Real(0.01), RhoQ1_comp, 1);
    state->uvel.setVal(0.1);
    state->vvel.setVal(0.1);
    land_surface.Update_Lsm_Vars_Lev(0, state->cons, state->uvel, state->vvel);
    // First row of Exec/DevTests/LandSurfaceModel_SLM/sndref. Set these
    // after the ERF-state update because that update populates the reference
    // atmospheric fields.
    set_synthetic_reference_atmosphere(
        land_surface, amrex::Real(857.0), amrex::Real(292.75),
        amrex::Real(15.541), amrex::Real(2.287272), amrex::Real(0.878001));
    land_surface.set_LSM_terrain_inputs(0, sst, landmask);
    land_surface.set_LSM_precip_input(0, &precip);
    land_surface.Advance(0, amrex::Real(10.0), amrex::Real(10.0), amrex::Real(0.0));

    EXPECT_NEAR(get_slm_data(land_surface, 0, "ref_t")->max(0),
                amrex::Real(292.75), amrex::Real(1.0e-12));
    EXPECT_NEAR(get_slm_data(land_surface, 0, "ref_q")->max(0),
                amrex::Real(0.015541), amrex::Real(1.0e-12));
    EXPECT_NEAR(get_slm_data(land_surface, 0, "ref_p")->max(0),
                amrex::Real(857.0), amrex::Real(1.0e-12));
    EXPECT_FALSE(get_slm_data(land_surface, 0, "tsurf")->contains_nan());
    EXPECT_FALSE(land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::t_flux)->contains_nan());
}

TEST_F(SLMInterfaceTest, ConsumesReferenceStyleSplitRadiationFields)
{
    // Daytime swlw row at t = 209.333328: swdn = 401 W/m2, lwdn = 352 W/m2.
    // SLM's reference-input convention is 70% direct, 30% diffuse, with
    // each component split equally between visible and NIR.
    const amrex::Real swdn = 401.0;
    const std::array<amrex::Real, 6> expected_radiation{
        amrex::Real(0.5) * (swdn * amrex::Real(0.7)),
        amrex::Real(0.5) * (swdn * amrex::Real(0.7)),
        amrex::Real(0.5) * (swdn * amrex::Real(0.3)),
        amrex::Real(0.5) * (swdn * amrex::Real(0.3)),
        amrex::Real(352.0), amrex::Real(1.0)};
    const auto result = run_synthetic_radiation_case(solver_choice, expected_radiation);

    EXPECT_TRUE(std::isfinite(result.soil_temperature));
    EXPECT_TRUE(std::isfinite(result.surface_temperature));
    for (int comp = 0; comp < 6; ++comp) {
        EXPECT_NEAR(result.radiation_fields[comp], expected_radiation[comp],
                    amrex::Real(1.0e-12));
    }
}

TEST_F(SLMInterfaceTest, AcceptsSyntheticSSTAndPrecipitationRow)
{
    // First sfc row: SST = 292.390 K and precipitation = 0 mm/s.
    // A later file value is used to cover positive precipitation as well.
    const auto lsm_box = get_slm_data(land_surface, 0, "tsurf")->boxArray();
    const auto lsm_dm = get_slm_data(land_surface, 0, "tsurf")->DistributionMap();
    const auto surface_box = make_surface_box_array(lsm_box);
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> sst(1);
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> landmask(1);
    sst[0].resize(1);
    landmask[0].resize(1);
    sst[0][0] = std::make_unique<amrex::MultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    landmask[0][0] = std::make_unique<amrex::iMultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    sst[0][0]->setVal(292.39);
    landmask[0][0]->setVal(1);
    amrex::MultiFab precip(surface_box, lsm_dm, 1, amrex::IntVect(0));
    precip.setVal(0.001157);

    land_surface.set_LSM_terrain_inputs(0, sst, landmask);
    land_surface.set_LSM_precip_input(0, &precip);

    // Terrain SST is stored on the SLM atmosphere/interface staging plane.
    auto* tsurf_mf = get_slm_data(land_surface, 0, "tsurf");
    auto* precip_mf = get_slm_data(land_surface, 0, "ref_precip");
    amrex::MFIter mfi(*tsurf_mf, amrex::TilingIfNotGPU());
    ASSERT_TRUE(mfi.isValid());
    const auto tsurf_arr = tsurf_mf->const_array(mfi);
    const auto precip_arr = precip_mf->const_array(mfi);
    EXPECT_NEAR(tsurf_arr(0, 0, 0), amrex::Real(292.39), amrex::Real(1.0e-12));
    EXPECT_NEAR(precip_arr(0, 0, -1), amrex::Real(0.001157), amrex::Real(1.0e-12));
}

TEST_F(SLMInterfaceTest, FirstAdvancePreservesLandSurfaceInterface)
{
    const auto lsm_box = get_slm_data(land_surface, 0, "tsurf")->boxArray();
    const auto lsm_dm = get_slm_data(land_surface, 0, "tsurf")->DistributionMap();
    const auto surface_box = make_surface_box_array(lsm_box);

    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> sst(1);
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> landmask(1);
    sst[0].resize(1);
    landmask[0].resize(1);
    sst[0][0] = std::make_unique<amrex::MultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    landmask[0][0] = std::make_unique<amrex::iMultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    sst[0][0]->setVal(301.0);
    landmask[0][0]->setVal(1);

    amrex::MultiFab precip(surface_box, lsm_dm, 1, amrex::IntVect(0));
    precip.setVal(0.0);

    land_surface.Update_Lsm_Vars_Lev(0, state->cons, state->uvel, state->vvel);
    land_surface.set_LSM_terrain_inputs(0, sst, landmask);
    land_surface.set_LSM_precip_input(0, &precip);
    land_surface.Advance(0, amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.0));
    land_surface.Update_State_Vars_Lev(0, state->cons);

    EXPECT_FALSE(state->cons.contains_nan(0, state->cons.nComp(), 0));
    EXPECT_NE(get_slm_data(land_surface, 0, "tsurf"), nullptr);
    EXPECT_NE(land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::t_flux), nullptr);
}

TEST_F(SLMInterfaceTest, AdvancesMixedLandAndNonLandCells)
{
    const auto lsm_box = get_slm_data(land_surface, 0, "tsurf")->boxArray();
    const auto lsm_dm = get_slm_data(land_surface, 0, "tsurf")->DistributionMap();
    const auto surface_box = make_surface_box_array(lsm_box);

    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> sst(1);
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> landmask(1);
    sst[0].resize(1);
    landmask[0].resize(1);
    sst[0][0] = std::make_unique<amrex::MultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    landmask[0][0] = std::make_unique<amrex::iMultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    sst[0][0]->setVal(301.0);

    set_checkerboard_landmask(*landmask[0][0]);

    amrex::MultiFab precip(surface_box, lsm_dm, 1, amrex::IntVect(0));
    precip.setVal(0.0);
    land_surface.Update_Lsm_Vars_Lev(0, state->cons, state->uvel, state->vvel);
    land_surface.set_LSM_terrain_inputs(0, sst, landmask);
    land_surface.set_LSM_precip_input(0, &precip);
    land_surface.Advance(0, amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.0));

    const auto* t_flux = land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::t_flux);
    const auto* q_flux = land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::q_flux);
    const auto* olen = land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::olen);
    ASSERT_FALSE(t_flux->contains_nan());
    ASSERT_FALSE(q_flux->contains_nan());
    ASSERT_FALSE(olen->contains_nan());

    // SLM fluxes start at lsm_undefined and SLM never writes them at non-land cells,
    // so the SurfaceLayer falls back to MOST there
    EXPECT_EQ(count_written_non_land_cells(*t_flux, *landmask[0][0]), 0);
}

TEST_F(SLMInterfaceTest, AcceptsNonIntegralAndRestartLikeTimes)
{
    const amrex::Real dt_values[] = {amrex::Real(0.3), amrex::Real(1.25)};
    const amrex::Real time_values[] = {amrex::Real(0.3), amrex::Real(17.75)};
    const amrex::Real start_values[] = {amrex::Real(0.0), amrex::Real(12.5)};

    for (int i = 0; i < 2; ++i) {
        land_surface.Update_Lsm_Vars_Lev(0, state->cons, state->uvel, state->vvel);
        land_surface.Advance(0, dt_values[i], time_values[i], start_values[i]);
        land_surface.Update_State_Vars_Lev(0, state->cons);
        EXPECT_FALSE(state->cons.contains_nan(0, state->cons.nComp(), 0));
    }
}

TEST_F(SLMInterfaceTest, CopiesSyntheticTerrainAndPrecipitationInputs)
{
    const auto lsm_box = get_slm_data(land_surface, 0, "tsurf")->boxArray();
    const auto lsm_dm = get_slm_data(land_surface, 0, "tsurf")->DistributionMap();
    const auto surface_box = make_surface_box_array(lsm_box);

    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> sst(1);
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> landmask(1);
    sst[0].resize(1);
    landmask[0].resize(1);
    sst[0][0] = std::make_unique<amrex::MultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    landmask[0][0] = std::make_unique<amrex::iMultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    sst[0][0]->setVal(301.25);
    landmask[0][0]->setVal(0);

    amrex::MultiFab precip(surface_box, lsm_dm, 1, amrex::IntVect(0));
    precip.setVal(4.5);

    land_surface.set_LSM_terrain_inputs(0, sst, landmask);
    land_surface.set_LSM_precip_input(0, &precip);

    auto* tsurf_mf = get_slm_data(land_surface, 0, "tsurf");
    auto* precip_mf = get_slm_data(land_surface, 0, "ref_precip");
    amrex::MFIter mfi(*tsurf_mf, amrex::TilingIfNotGPU());
    ASSERT_TRUE(mfi.isValid());
    const auto tsurf_arr = tsurf_mf->const_array(mfi);
    const auto precip_arr = precip_mf->const_array(mfi);
    EXPECT_NEAR(tsurf_arr(0, 0, 0), amrex::Real(301.25), amrex::Real(1.0e-12));
    EXPECT_NEAR(precip_arr(0, 0, -1), amrex::Real(4.5), amrex::Real(1.0e-12));
}

TEST_F(SLMInterfaceTest, InitializesIndependentMultilevelSLMState)
{
    const amrex::Box coarse_box(
        amrex::IntVect(AMREX_D_DECL(0, 0, 0)),
        amrex::IntVect(AMREX_D_DECL(1, 1, 7)));
    const amrex::Box fine_box(
        amrex::IntVect(AMREX_D_DECL(0, 0, 0)),
        amrex::IntVect(AMREX_D_DECL(3, 3, 7)));

    SLMTestState coarse(coarse_box);
    SLMTestState fine(fine_box);
    LandSurface multilevel;
    SolverChoice& sc = solver_choice;
    multilevel.ReSize(2);
    multilevel.SetModel<SLM>();
    multilevel.Define(0, sc);
    multilevel.Define(1, sc);

    std::unique_ptr<amrex::MultiFab> coarse_z;
    std::unique_ptr<amrex::MultiFab> fine_z;
    multilevel.Init(0, coarse.cons, coarse.uvel, coarse.vvel,
                    coarse.geom, amrex::Real(0.3), coarse_z);
    multilevel.Init(1, fine.cons, fine.uvel, fine.vvel,
                    fine.geom, amrex::Real(0.3), fine_z);

    ASSERT_NE(get_slm_data(multilevel, 0, "tsurf"), nullptr);
    ASSERT_NE(get_slm_data(multilevel, 1, "tsurf"), nullptr);
    ASSERT_NE(multilevel.Get_Flux_Ptr(0, LsmFlux_SLM::t_flux), nullptr);
    ASSERT_NE(multilevel.Get_Flux_Ptr(1, LsmFlux_SLM::t_flux), nullptr);
    EXPECT_EQ(multilevel.Get_Lsm_Geom(0).Domain().length(0), 2);
    EXPECT_EQ(multilevel.Get_Lsm_Geom(1).Domain().length(0), 4);
    EXPECT_EQ(multilevel.Get_DataName(0), "tsurf");
    EXPECT_EQ(multilevel.Get_FluxName(0), "t_flux");

    for (int lev = 0; lev < 2; ++lev) {
        for (int var = 0; var < multilevel.Get_Data_Size(); ++var) {
            ASSERT_NE(multilevel.Get_Data_Ptr(lev, var), nullptr);
            EXPECT_EQ(multilevel.Get_DataIdx(lev, multilevel.Get_DataName(var)), var);
        }
        for (int var = 0; var < multilevel.Get_Flux_Size(); ++var) {
            ASSERT_NE(multilevel.Get_Flux_Ptr(lev, var), nullptr);
            EXPECT_EQ(multilevel.Get_FluxIdx(lev, multilevel.Get_FluxName(var)), var);
        }
        EXPECT_EQ(get_slm_data(multilevel, lev, "tsurf")->nGrowVect(),
                  amrex::IntVect(1));
        EXPECT_EQ(multilevel.Get_Flux_Ptr(lev, LsmFlux_SLM::t_flux)->nGrowVect(),
                  amrex::IntVect(1, 1, 0));
    }

    get_slm_data(multilevel, 0, "tsurf")->setVal(271.0);
    EXPECT_NE(get_slm_data(multilevel, 1, "tsurf")->max(0),
              amrex::Real(271.0));
}

TEST_F(SLMInterfaceTest, TransfersRawInputStateFromLevelZero)
{
    ScopedSLMParameterFile parameter_file;
    initialize_multilevel(2, InitType::WRFInput);
    seed_transfer_state(0, amrex::Real(285.0), amrex::Real(290.0),
                        amrex::Real(0.4), amrex::Real(3.0));

    land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                         LSMTransferMode::RawInput);

    EXPECT_NEAR(get_slm_data(land_surface, 1, "tsurf")->max(0),
                amrex::Real(285.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(get_slm_data(land_surface, 1, "tsoil")->max(0),
                amrex::Real(290.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(get_slm_data(land_surface, 1, "wsoil")->max(0),
                amrex::Real(0.4), amrex::Real(1.0e-12));
    EXPECT_NEAR(land_surface.Get_Flux_Ptr(1, LsmFlux_SLM::t_flux)->max(0),
                amrex::Real(3.0), amrex::Real(1.0e-12));
}

// Motivation: the vegetation and soil types are categories, and a fine level made from a
// coarser one must get its coarse cell's category.  A linear interpolation gives values
// between two categories, which SLM then truncates to a third (17, water, and 5 next to it
// on a coastline become 12, cropland).
TEST_F(SLMInterfaceTest, TransfersCategoriesPiecewiseConstant)
{
    ScopedSLMParameterFile parameter_file;
    initialize_multilevel(3, InitType::WRFInput);

    // On level 1 (4 x 4) a ramp of categories 1, 4, 7, 10 in x for the vegetation type and
    // in y for the soil type, which a limited linear interpolation would not flatten
    auto* coarse_veg  = get_slm_data(land_surface, 1, "vegtype");
    auto* coarse_soil = get_slm_data(land_surface, 1, "soiltype");
    ASSERT_NE(coarse_veg, nullptr);
    ASSERT_NE(coarse_soil, nullptr);
    set_category_ramps(*coarse_veg, *coarse_soil);

    land_surface.Initialize_From_Source(2, 1, amrex::IntVect(2),
                                         LSMTransferMode::RawInput);

    const auto* fine_veg  = get_slm_data(land_surface, 2, "vegtype");
    const auto* fine_soil = get_slm_data(land_surface, 2, "soiltype");
    ASSERT_NE(fine_veg, nullptr);
    ASSERT_NE(fine_soil, nullptr);
    int n_checked = 0;
    for (amrex::MFIter mfi(*fine_veg); mfi.isValid(); ++mfi) {
        const amrex::Box box = mfi.validbox();
        const auto veg_arr  = fine_veg->const_array(mfi);
        const auto soil_arr = fine_soil->const_array(mfi);
        for (int k = box.smallEnd(2); k <= box.bigEnd(2); ++k) {
        for (int j = box.smallEnd(1); j <= box.bigEnd(1); ++j) {
        for (int i = box.smallEnd(0); i <= box.bigEnd(0); ++i) {
            EXPECT_EQ(veg_arr (i, j, k), amrex::Real(1 + 3*(i/2))) << "at " << i << "," << j;
            EXPECT_EQ(soil_arr(i, j, k), amrex::Real(1 + 3*(j/2))) << "at " << i << "," << j;
            ++n_checked;
        }
        }
        }
    }
    EXPECT_GT(n_checked, 0);
}

// Motivation (erf-model/ERF#5558): SLM keeps the vegetation fraction and its range in the
// surface plane k = 0 and the top soil layer, but a level made from another gets only the soil
// layers. The k = 0 plane kept the 1 (fraction) and 0 (range) of Init, and the fraction 1 was
// then copied over the transferred one, so the canopy covered every cell of the new level.
// The source differs across its two columns of coarse cells, so each fine cell must also take
// its own coarse cell's side.
TEST_F(SLMInterfaceTest, ProcessedTransferKeepsTheVegetationFraction)
{
    initialize_multilevel(2);
    seed_transfer_state(0, amrex::Real(290.0), amrex::Real(290.0),
                        amrex::Real(0.3), amrex::Real(0.0));
    struct Field { const char* name; amrex::Real west, east; };
    const Field fields[] = {{"veg_frac", 0.30, 0.50}, {"veg_frac_min", 0.10, 0.20},
                            {"veg_frac_max", 0.60, 0.80}};
    for (const Field& f : fields) {
        auto* mf = get_slm_data(land_surface, 0, f.name);
        for (int j = 0; j < 2; ++j) {
            set_cell_value(*mf, amrex::IntVect(AMREX_D_DECL(0, j, -1)), f.west);
            set_cell_value(*mf, amrex::IntVect(AMREX_D_DECL(1, j, -1)), f.east);
        }
    }

    land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                         LSMTransferMode::ProcessedState);

    for (const Field& f : fields) {
        const auto* mf = get_slm_data(land_surface, 1, f.name);
        amrex::Real west_max = std::numeric_limits<amrex::Real>::lowest();
        amrex::Real east_min = std::numeric_limits<amrex::Real>::max();
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                const amrex::Real top = value_at(*mf, amrex::IntVect(AMREX_D_DECL(i, j, -1)));
                const amrex::Real sfc = value_at(*mf, amrex::IntVect(AMREX_D_DECL(i, j, 0)));
                EXPECT_EQ(sfc, top) << f.name << " at (" << i << ", " << j << ")";
                EXPECT_GE(top, f.west) << f.name << " at (" << i << ", " << j << ")";
                EXPECT_LE(top, f.east) << f.name << " at (" << i << ", " << j << ")";
                if (i < 2) { west_max = std::max(west_max, top); }
                else       { east_min = std::min(east_min, top); }
            }
        }
        // The fine cells over the west coarse column are not the east column's values
        EXPECT_LT(west_max, east_min) << f.name;
    }
}

TEST_F(SLMInterfaceTest, TransfersProcessedStateFromLevelZero)
{
    initialize_multilevel(2);
    seed_transfer_state(0, amrex::Real(286.0), amrex::Real(291.0),
                        amrex::Real(0.45), amrex::Real(4.0));

    land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                         LSMTransferMode::ProcessedState);

    EXPECT_NEAR(get_slm_data(land_surface, 1, "tsurf")->max(0),
                amrex::Real(286.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(get_slm_data(land_surface, 1, "tsoil")->max(0),
                amrex::Real(291.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(get_slm_data(land_surface, 1, "wsoil")->max(0),
                amrex::Real(0.45), amrex::Real(1.0e-12));
    EXPECT_NEAR(land_surface.Get_Flux_Ptr(1, LsmFlux_SLM::t_flux)->max(0),
                amrex::Real(4.0), amrex::Real(1.0e-12));
    EXPECT_FALSE(get_slm_data(land_surface, 1, "tsurf")->contains_nan());
    EXPECT_FALSE(land_surface.Get_Flux_Ptr(1, LsmFlux_SLM::olen)->contains_nan());
}

TEST_F(SLMInterfaceTest, UsesCumulativeAndParentSourceRatios)
{
    initialize_multilevel(3);
    seed_transfer_state(0, amrex::Real(287.0), amrex::Real(292.0),
                        amrex::Real(0.5), amrex::Real(5.0));
    seed_transfer_state(1, amrex::Real(288.0), amrex::Real(293.0),
                        amrex::Real(0.55), amrex::Real(6.0));
    set_surface_temperature_gradient(land_surface, 0, amrex::Real(287.0));
    set_surface_temperature_gradient(land_surface, 1, amrex::Real(288.0));

    land_surface.Initialize_From_Source(2, 0, amrex::IntVect(4),
                                         LSMTransferMode::ProcessedState);
    EXPECT_NEAR(surface_temperature_at(
                    2, amrex::IntVect(AMREX_D_DECL(4, 4, -1))),
                amrex::Real(290.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(land_surface.Get_Flux_Ptr(2, LsmFlux_SLM::t_flux)->max(0),
                amrex::Real(5.0), amrex::Real(1.0e-12));

    land_surface.Initialize_From_Source(2, 1, amrex::IntVect(2),
                                         LSMTransferMode::ProcessedState);
    EXPECT_NEAR(surface_temperature_at(
                    2, amrex::IntVect(AMREX_D_DECL(6, 6, -1))),
                amrex::Real(297.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(land_surface.Get_Flux_Ptr(2, LsmFlux_SLM::t_flux)->max(0),
                amrex::Real(6.0), amrex::Real(1.0e-12));
}

TEST_F(SLMInterfaceTest, RemakePreservesProcessedState)
{
    seed_transfer_state(0, amrex::Real(289.0), amrex::Real(294.0),
                        amrex::Real(0.6), amrex::Real(7.0));

    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    amrex::Vector<amrex::BCRec> domain_bcs_type = make_domain_bcs_type();
    amrex::IntVect ref_ratio(1);
    amrex::Vector<amrex::Vector<std::string>> nc_init_file;
    land_surface.Remake_Level(0, state->cons, state->uvel, state->vvel,
                              state->geom, state->geom, domain_bcs_type,
                              ref_ratio, amrex::Real(1.0), z_phys_nd,
                              nc_init_file);

    EXPECT_NEAR(get_slm_data(land_surface, 0, "tsurf")->max(0),
                amrex::Real(289.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(get_slm_data(land_surface, 0, "tsoil")->max(0),
                amrex::Real(294.0), amrex::Real(1.0e-12));
    EXPECT_NEAR(get_slm_data(land_surface, 0, "wsoil")->max(0),
                amrex::Real(0.6), amrex::Real(1.0e-12));
    EXPECT_NEAR(land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::t_flux)->max(0),
                amrex::Real(7.0), amrex::Real(1.0e-12));
}

TEST_F(SLMInterfaceTest, CheckpointWritesAndReadsSyntheticState)
{
    const std::filesystem::path checkpoint =
        erf_gtest_temp_path("erf_slm_unit_checkpoint");
    std::filesystem::remove_all(checkpoint);
    std::filesystem::create_directories(checkpoint / "Level_0");

    land_surface.Update_Lsm_Vars_Lev(0, state->cons, state->uvel, state->vvel);
    land_surface.Advance(0, amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.0));
    land_surface.WriteCheckpoint(0, checkpoint.string());

    const std::filesystem::path header = checkpoint / "Level_0" / "SLM_Header";
    ASSERT_TRUE(std::filesystem::exists(header));
    {
        std::ifstream header_stream(header);
        std::string header_text((std::istreambuf_iterator<char>(header_stream)),
                                std::istreambuf_iterator<char>());
        EXPECT_NE(header_text.find("Checkpoint file for SLM"), std::string::npos);
    }

    land_surface.ReadCheckpoint(0, checkpoint.string());
    EXPECT_FALSE(get_slm_data(land_surface, 0, "tsurf")->contains_nan());
    EXPECT_FALSE(land_surface.Get_Flux_Ptr(0, LsmFlux_SLM::t_flux)->contains_nan());

    std::filesystem::remove_all(checkpoint);
}

TEST_F(SLMInterfaceTest, ReadsDirectSLMCheckpointIntoFreshSLM)
{
    const std::filesystem::path checkpoint =
        erf_gtest_temp_path("erf_slm_unit_checkpoint_fresh");
    std::filesystem::remove_all(checkpoint);
    std::filesystem::create_directories(checkpoint / "Level_0");

    land_surface.Update_Lsm_Vars_Lev(0, state->cons, state->uvel, state->vvel);
    land_surface.Advance(0, amrex::Real(0.3), amrex::Real(0.3), amrex::Real(0.0));
    land_surface.WriteCheckpoint(0, checkpoint.string());

    const std::filesystem::path header = checkpoint / "Level_0" / "SLM_Header";
    ASSERT_TRUE(std::filesystem::exists(header));

    LandSurface restored;
    restored.ReSize(1);
    restored.SetModel<SLM>();
    restored.Define(0, solver_choice);
    std::unique_ptr<amrex::MultiFab> z_phys_nd;
    restored.Init(0, state->cons, state->uvel, state->vvel,
                  state->geom, amrex::Real(1.0), z_phys_nd);
    restored.ReadCheckpoint(0, checkpoint.string());

    // ERF writes and restores the public LsmData*/LsmFlux* files around this
    // direct SLM checkpoint call.  This test intentionally checks only the
    // direct SLM API: it must read its own checkpoint into a fresh object and
    // leave the exposed fields finite and geometrically valid.
    EXPECT_EQ(restored.Get_Lsm_Geom(0).Domain(),
              land_surface.Get_Lsm_Geom(0).Domain());
    for (int var = 0; var < restored.Get_Data_Size(); ++var) {
        EXPECT_FALSE(restored.Get_Data_Ptr(0, var)->contains_nan());
    }
    for (int var = 0; var < restored.Get_Flux_Size(); ++var) {
        EXPECT_FALSE(restored.Get_Flux_Ptr(0, var)->contains_nan());
    }

    std::filesystem::remove_all(checkpoint);
}

// Motivation: SLM used to remap every WRF land category above 16 to 14.  Each category now
// reaches init_landtype unchanged and takes its parameters from the Noah-MP MODIS table.
TEST_F(SLMInterfaceTest, LandTypesTakeParametersFromNoahMPTable)
{
    const std::filesystem::path checkpoint = erf_gtest_temp_path("erf_slm_unit_landtypes");
    const amrex::Real tol = amrex::Real(1.0e-5);

    for (const auto& expected : expected_land_params()) {
        initialize_multilevel(2);
        seed_transfer_state(0, amrex::Real(290.0), amrex::Real(290.0),
                            amrex::Real(0.4), amrex::Real(0.0));
        get_slm_data(land_surface, 0, "vegtype")->setVal(expected.landtype);
        land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                             LSMTransferMode::ProcessedState);

        std::filesystem::remove_all(checkpoint);
        std::filesystem::create_directories(checkpoint / "Level_1");
        land_surface.WriteCheckpoint(1, checkpoint.string());

        const std::string label = "landtype " + std::to_string(expected.landtype);
        const std::vector<std::pair<std::string, amrex::Real>> fields{
            {"landtype", amrex::Real(expected.landtype)},
            {"ztop", expected.ztop},
            {"z0_sfc", expected.z0},
            {"Khai_L", expected.khai_l},
            {"Rc_min", expected.rc_min},
            {"Rgl", expected.rgl},
            {"hs_rc", expected.hs_rc}};
        for (const auto& [name, value] : fields) {
            const auto [lo, hi] = read_checkpoint_range(checkpoint, 1, name);
            EXPECT_NEAR(lo, value, tol) << name << " min for " << label;
            EXPECT_NEAR(hi, value, tol) << name << " max for " << label;
        }

        const auto [disp_lo, disp_hi] = read_checkpoint_range(checkpoint, 1, "disp_hgt");
        EXPECT_NEAR(disp_lo, amrex::Real(0.65) * expected.ztop, tol) << label;
        EXPECT_NEAR(disp_hi, amrex::Real(0.65) * expected.ztop, tol) << label;

        if (expected.vegetype == 1) {
            // A vegetated type has a nonzero Rgl, so the radiation stress term cannot divide by zero
            EXPECT_GT(read_checkpoint_range(checkpoint, 1, "Rgl").first, amrex::Real(0.0)) << label;
        }
    }
    std::filesystem::remove_all(checkpoint);
}

// Motivation (erf-model/ERF#5557): WRF's urban local climate zones (LU_INDEX and IVGTYP
// 51-61, from use_wudapt_lcz) stopped SLM at the start. They are urban, so SLM takes them as
// urban and built-up (class 13), also on a level made from it, and also when that level is
// made from one whose categories were never normalized; vegtype then holds class 13 too,
// since radiation_noahmp indexes its tables with it. A category that is neither MODIS nor a
// zone, or is not finite, still stops the run.
TEST_F(SLMInterfaceTest, UrbanLocalClimateZonesAreUrban)
{
    ScopedSLMParameterFile parameter_file;
    ScopedThrowOnAbort throw_on_abort;
    const amrex::IntVect top_lcz(AMREX_D_DECL(0, 0, -1));
    const amrex::IntVect top_grass(AMREX_D_DECL(1, 1, -1));

    for (const int zone : {51, 55, 61}) {
        initialize_multilevel(2, InitType::WRFInput);
        auto& level = *multilevel_states[0];
        level.cons.setVal(amrex::Real(1.0), Rho_comp, 1);
        level.cons.setVal(amrex::Real(300.0), RhoTheta_comp, 1);
        level.cons.setVal(amrex::Real(0.01), RhoQ1_comp, 1);
        seed_transfer_state(0, amrex::Real(295.0), amrex::Real(295.0),
                            amrex::Real(0.2), amrex::Real(0.0));
        // The category is in the top soil layer, where the wrfinput reader writes it; the
        // fourth column stays grassland
        auto* vegtype = get_slm_data(land_surface, 0, "vegtype");
        for (const auto& iv : {top_lcz, amrex::IntVect(AMREX_D_DECL(1, 0, -1)),
                               amrex::IntVect(AMREX_D_DECL(0, 1, -1))}) {
            set_cell_value(*vegtype, iv, amrex::Real(zone));
        }

        testing::internal::CaptureStdout();
        land_surface.Update_Lsm_Vars_Lev(0, level.cons, level.uvel, level.vvel);
        const std::string log = testing::internal::GetCapturedStdout();

        EXPECT_EQ(value_at(*vegtype, top_lcz), amrex::Real(13.0)) << "zone " << zone;
        EXPECT_EQ(value_at(*vegtype, top_grass), amrex::Real(10.0)) << "zone " << zone;
        if (amrex::ParallelDescriptor::IOProcessor()) {
            EXPECT_NE(log.find("hold a WRF urban local climate zone (51-61)"), std::string::npos)
                << log;
        }

        EXPECT_NO_THROW(land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                                            LSMTransferMode::ProcessedState))
            << "zone " << zone;
        EXPECT_EQ(value_at(*get_slm_data(land_surface, 1, "vegtype"),
                           amrex::IntVect(AMREX_D_DECL(0, 0, -1))), amrex::Real(13.0))
            << "zone " << zone;
    }

    // A level made from one that still holds the zone as read
    for (const int zone : {51, 61}) {
        initialize_multilevel(2, InitType::WRFInput);
        seed_transfer_state(0, amrex::Real(295.0), amrex::Real(295.0),
                            amrex::Real(0.2), amrex::Real(0.0));
        set_cell_value(*get_slm_data(land_surface, 0, "vegtype"), top_lcz, amrex::Real(zone));
        EXPECT_NO_THROW(land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                                            LSMTransferMode::ProcessedState))
            << "zone " << zone;
        EXPECT_EQ(value_at(*get_slm_data(land_surface, 1, "vegtype"), top_lcz), amrex::Real(13.0))
            << "zone " << zone << " made from a level that was not normalized";
    }

    {
        initialize_multilevel(1, InitType::WRFInput);
        seed_transfer_state(0, amrex::Real(295.0), amrex::Real(295.0),
                            amrex::Real(0.2), amrex::Real(0.0));
        set_cell_value(*get_slm_data(land_surface, 0, "vegtype"), top_lcz,
                       std::numeric_limits<amrex::Real>::quiet_NaN());
        auto& level = *multilevel_states[0];
        try {
            land_surface.Update_Lsm_Vars_Lev(0, level.cons, level.uvel, level.vvel);
            ADD_FAILURE() << "expected an abort for a NaN vegetation category";
        } catch (const amrex::RuntimeError& e) {
            const std::string msg(e.what());
            EXPECT_NE(msg.find("1 cells of level 0 hold others, none of them finite"),
                      std::string::npos) << msg;
        }
    }

    for (const int bad : {22, 50, 62}) {
        initialize_multilevel(1, InitType::WRFInput);
        seed_transfer_state(0, amrex::Real(295.0), amrex::Real(295.0),
                            amrex::Real(0.2), amrex::Real(0.0));
        auto* vegtype = get_slm_data(land_surface, 0, "vegtype");
        set_cell_value(*vegtype, top_lcz, amrex::Real(bad));
        auto& level = *multilevel_states[0];
        try {
            land_surface.Update_Lsm_Vars_Lev(0, level.cons, level.uvel, level.vvel);
            ADD_FAILURE() << "expected an abort for vegetation category " << bad;
        } catch (const amrex::RuntimeError& e) {
            const std::string msg(e.what());
            EXPECT_NE(msg.find("urban local climate zone 51-61; 1 cells of level 0 hold others, "
                               "from " + std::to_string(bad) + " to " + std::to_string(bad)),
                      std::string::npos) << msg;
        }
    }
}

TEST_F(SLMInterfaceTest, CanopyWaterCapacityUsesLAIAndSAIOnly)
{
    initialize_multilevel(2);
    seed_transfer_state(0, amrex::Real(290.0), amrex::Real(290.0),
                        amrex::Real(0.4), amrex::Real(0.0));
    land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                         LSMTransferMode::ProcessedState);

    // seed_transfer_state sets LAI to 2 and SAI starts at 0, so no trunk term from
    // canopy height and basal area is added
    const std::filesystem::path checkpoint = erf_gtest_temp_path("erf_slm_unit_mwmx");
    std::filesystem::remove_all(checkpoint);
    std::filesystem::create_directories(checkpoint / "Level_1");
    land_surface.WriteCheckpoint(1, checkpoint.string());

    const auto [lo, hi] = read_checkpoint_range(checkpoint, 1, "mw_mx");
    EXPECT_NEAR(lo, amrex::Real(0.2), amrex::Real(1.0e-6));
    EXPECT_NEAR(hi, amrex::Real(0.2), amrex::Real(1.0e-6));
    std::filesystem::remove_all(checkpoint);
}

TEST_F(SLMInterfaceTest, CheckpointOmitsRemovedBAIAndAlbedoFields)
{
    const std::filesystem::path checkpoint = erf_gtest_temp_path("erf_slm_unit_removed");
    std::filesystem::remove_all(checkpoint);
    std::filesystem::create_directories(checkpoint / "Level_0");
    land_surface.WriteCheckpoint(0, checkpoint.string());

    const std::filesystem::path level = checkpoint / "Level_0";
    EXPECT_TRUE(std::filesystem::exists(level / "SLM_ztop_H"));
    for (const char* removed : {"BAI", "albedovis_v", "albedonir_v", "albedovis_s",
                                "albedonir_s"}) {
        EXPECT_FALSE(std::filesystem::exists(level / (std::string("SLM_") + removed + "_H")))
            << removed;
    }
    std::filesystem::remove_all(checkpoint);
}

TEST_F(SLMInterfaceTest, InitialSurfaceAlbedosAreDefault)
{
    land_surface.Update_Lsm_Vars_Lev(0, state->cons, state->uvel, state->vvel);
    for (const char* name : {"alb_nir_sfc", "alb_vis_sfc", "alb_nir_sfc_diff",
                             "alb_vis_sfc_diff"}) {
        const auto* albedo = get_slm_data(land_surface, 0, name);
        int n_checked = 0;
        for (amrex::MFIter mfi(*albedo); mfi.isValid(); ++mfi) {
            if (mfi.validbox().contains(amrex::IntVect(AMREX_D_DECL(0, 0, -1)))) {
                EXPECT_NEAR(albedo->const_array(mfi)(0, 0, -1), amrex::Real(0.2),
                            amrex::Real(1.0e-6)) << name;
                ++n_checked;
            }
        }
        EXPECT_EQ(n_checked, 1) << name;
    }
}

TEST_F(SLMInterfaceTest, ProcessedStateRejectsCategoriesOutsideRange)
{
    ScopedThrowOnAbort throw_on_abort;
    for (const int bad : {-1, 22}) {
        initialize_multilevel(2);
        seed_transfer_state(0, amrex::Real(290.0), amrex::Real(290.0),
                            amrex::Real(0.4), amrex::Real(0.0));
        get_slm_data(land_surface, 0, "vegtype")->setVal(bad);
        try {
            land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                                 LSMTransferMode::ProcessedState);
            ADD_FAILURE() << "expected an abort for category " << bad;
        } catch (const amrex::RuntimeError& e) {
            EXPECT_NE(std::string(e.what()).find("[0, 21]"), std::string::npos) << e.what();
        }
    }
}

TEST_F(SLMInterfaceTest, WRFInputRequiresParameterFile)
{
    ScopedThrowOnAbort throw_on_abort;
    for (const InitType init_type : {InitType::WRFInput, InitType::Metgrid}) {
        try {
            initialize_multilevel(1, init_type);
            ADD_FAILURE() << "expected an abort without slm.use_parameter_file";
        } catch (const amrex::RuntimeError& e) {
            EXPECT_NE(std::string(e.what()).find("use_parameter_file"), std::string::npos)
                << e.what();
        }
    }
}

TEST_F(SLMInterfaceTest, MonthlyLaiAndSaiInputsMustBeSuppliedTogether)
{
    ScopedThrowOnAbort throw_on_abort;
    amrex::ParmParse pp("slm");
    pp.add("interpolate_lai", true);

    for (const char* input : {"lai", "sai"}) {
        pp.add(input, "0.0");
        try {
            initialize_multilevel(1);
            ADD_FAILURE() << "expected an abort when only slm." << input << " is supplied";
        } catch (const amrex::RuntimeError& e) {
            EXPECT_NE(std::string(e.what()).find("slm.lai and slm.sai"), std::string::npos)
                << e.what();
        }
        pp.remove(input);
    }

    pp.remove("interpolate_lai");
}

TEST_F(SLMInterfaceTest, SeasonalLaiRejectsUsgsLandCategories)
{
    ScopedSLMParameterFile parameter_file;
    ScopedThrowOnAbort throw_on_abort;
    amrex::ParmParse pp("slm");
    pp.add("interpolate_lai", true);
    pp.add("veg_dataset", "usgs");
    try {
        initialize_multilevel(1);
        ADD_FAILURE() << "expected an abort for USGS seasonal LAI/SAI";
    } catch (const amrex::RuntimeError& e) {
        EXPECT_NE(std::string(e.what()).find("interpolate_lai requires"), std::string::npos)
            << e.what();
    }
    pp.remove("veg_dataset");
    pp.remove("interpolate_lai");
}

// plt_lsm writes the WRF-compatible 3-D lai field, while plt_lsm_2D writes SLM's
// local LAI.  The surface plane must follow the seasonal update rather than retain
// the value copied from the initial input state. This also verifies that the
// parameter-file climatology supplies both tables without explicit slm.lai/slm.sai.
TEST_F(SLMInterfaceTest, SeasonalLaiSynchronizesWrfCompatibleSurfaceField)
{
    ScopedSLMParameterFile parameter_file;
    amrex::ParmParse pp("slm");
    pp.add("interpolate_lai", true);
    initialize_multilevel(1);

    auto& level = *multilevel_states[0];
    set_level_atmosphere(level);
    get_slm_data(land_surface, 0, "vegtype")->setVal(10.0);
    get_slm_data(land_surface, 0, "soiltype")->setVal(1.0);
    get_slm_data(land_surface, 0, "lai")->setVal(9.0);
    advance_land_level(land_surface, level, 1);

    const auto* lai = get_slm_data(land_surface, 0, "lai");
    const amrex::IntVect surface(AMREX_D_DECL(0, 0, -1));
    EXPECT_NEAR(value_at(*lai, surface), amrex::Real(0.4), amrex::Real(1.0e-6));

    // Noah-MP centers its equally spaced monthly climatology values at mid-month.
    // On 16 June at noon in its 365-day calendar, category 10 is 0.973973 of
    // the way from May (LAI = 1.2, SAI = 0.3) to June (LAI = 3.0, SAI = 0.4).
    const amrex::Real june_16_noon = amrex::Real(166.5 * 86400.0);
    advance_land_level(land_surface, level, 1, june_16_noon - amrex::Real(0.3));
    const amrex::Real may_weight = amrex::Real(5.5) - amrex::Real(12.0) * amrex::Real(166.5) / amrex::Real(365.0);
    const amrex::Real expected_lai = may_weight * amrex::Real(1.2) +
                                     (amrex::Real(1.0) - may_weight) * amrex::Real(3.0);
    const amrex::Real expected_sai = may_weight * amrex::Real(0.3) +
                                     (amrex::Real(1.0) - may_weight) * amrex::Real(0.4);
    EXPECT_NEAR(value_at(*lai, surface), expected_lai, amrex::Real(1.0e-6));

    // mw_mx is calculated from both fields, so this independently verifies that
    // the parameter-file SAI table is loaded and interpolated with LAI.
    const std::filesystem::path checkpoint = erf_gtest_temp_path("erf_slm_unit_seasonal_lai");
    std::filesystem::remove_all(checkpoint);
    std::filesystem::create_directories(checkpoint / "Level_0");
    land_surface.WriteCheckpoint(0, checkpoint.string());
    const auto [mw_mx_lo, mw_mx_hi] = read_checkpoint_range(checkpoint, 0, "mw_mx");
    const amrex::Real expected_mw_mx = amrex::Real(0.1) * (expected_lai + expected_sai);
    EXPECT_NEAR(mw_mx_lo, expected_mw_mx, amrex::Real(1.0e-6));
    EXPECT_NEAR(mw_mx_hi, expected_mw_mx, amrex::Real(1.0e-6));
    std::filesystem::remove_all(checkpoint);

    pp.remove("interpolate_lai");
}

// Noah-MP shifts the table climatology by half a year below the equator.  Check
// both signs in one update so a latitude field that is ignored, or a domain-wide
// rather than per-column shift, fails the test.
TEST_F(SLMInterfaceTest, SeasonalLaiUsesPerColumnHemisphere)
{
    ScopedSLMParameterFile parameter_file;
    amrex::ParmParse pp("slm");
    pp.add("interpolate_lai", true);
    initialize_multilevel(1);

    auto& level = *multilevel_states[0];
    set_level_atmosphere(level);
    get_slm_data(land_surface, 0, "vegtype")->setVal(10.0);
    get_slm_data(land_surface, 0, "soiltype")->setVal(1.0);
    const auto* lai = get_slm_data(land_surface, 0, "lai");
    const amrex::BoxArray surface_boxes = make_surface_box_array(lai->boxArray());
    amrex::MultiFab latitude(surface_boxes, lai->DistributionMap(), 1, amrex::IntVect(0));
    latitude.setVal(amrex::Real(-30.0));
    set_cell_value(latitude, amrex::IntVect(AMREX_D_DECL(0, 0, 0)), amrex::Real(30.0));

    const amrex::Real june_16_noon = amrex::Real(166.5 * 86400.0);
    advance_land_level(land_surface, level, 1, june_16_noon - amrex::Real(0.3), 1, &latitude);

    const amrex::Real north_weight = amrex::Real(5.5) - amrex::Real(12.0) * amrex::Real(166.5) / amrex::Real(365.0);
    const amrex::Real expected_north = north_weight * amrex::Real(1.2) +
                                       (amrex::Real(1.0) - north_weight) * amrex::Real(3.0);
    // A half-year shift gives day 349, which lies between November (0.5) and
    // December (0.4) for MODIS category 10.
    const amrex::Real south_weight = amrex::Real(11.5) - amrex::Real(12.0) * amrex::Real(349.0) / amrex::Real(365.0);
    const amrex::Real expected_south = south_weight * amrex::Real(0.5) +
                                       (amrex::Real(1.0) - south_weight) * amrex::Real(0.4);
    const amrex::Real expected_north_sai = north_weight * amrex::Real(0.3) +
                                           (amrex::Real(1.0) - north_weight) * amrex::Real(0.4);
    const amrex::Real expected_south_sai = south_weight * amrex::Real(0.4) +
                                           (amrex::Real(1.0) - south_weight) * amrex::Real(0.4);
    EXPECT_NEAR(value_at(*lai, amrex::IntVect(AMREX_D_DECL(0, 0, -1))),
                expected_north, amrex::Real(1.0e-6));
    EXPECT_NEAR(value_at(*lai, amrex::IntVect(AMREX_D_DECL(1, 0, -1))),
                expected_south, amrex::Real(1.0e-6));
    // mw_mx is 0.1 * (LAI + SAI), and its extrema retain the separate north
    // and south values in this two-column setup.  This verifies that SAI uses
    // the same per-column phase shift even though it is not an ERF I/O field.
    const std::filesystem::path checkpoint = erf_gtest_temp_path("erf_slm_unit_hemisphere_lai");
    std::filesystem::remove_all(checkpoint);
    std::filesystem::create_directories(checkpoint / "Level_0");
    land_surface.WriteCheckpoint(0, checkpoint.string());
    const auto [mw_mx_lo, mw_mx_hi] = read_checkpoint_range(checkpoint, 0, "mw_mx");
    const amrex::Real expected_north_mw_mx = amrex::Real(0.1) *
        (expected_north + expected_north_sai);
    const amrex::Real expected_south_mw_mx = amrex::Real(0.1) *
        (expected_south + expected_south_sai);
    EXPECT_NEAR(mw_mx_lo, expected_south_mw_mx, amrex::Real(1.0e-6));
    EXPECT_NEAR(mw_mx_hi, expected_north_mw_mx, amrex::Real(1.0e-6));
    std::filesystem::remove_all(checkpoint);

    pp.remove("interpolate_lai");
}

TEST_F(SLMInterfaceTest, SeasonalLaiUsesScalarLatitudeFallback)
{
    ScopedSLMParameterFile parameter_file;
    amrex::ParmParse pp("slm");
    pp.add("interpolate_lai", true);
    solver_choice.latitude = amrex::Real(-30.0);
    initialize_multilevel(1);

    auto& level = *multilevel_states[0];
    set_level_atmosphere(level);
    get_slm_data(land_surface, 0, "vegtype")->setVal(10.0);
    get_slm_data(land_surface, 0, "soiltype")->setVal(1.0);
    const auto* lai = get_slm_data(land_surface, 0, "lai");

    const amrex::Real june_16_noon = amrex::Real(166.5 * 86400.0);
    advance_land_level(land_surface, level, 1, june_16_noon - amrex::Real(0.3));

    // With no per-column latitude field, a negative erf.latitude selects the
    // same half-year shift that Noah-MP uses in the Southern Hemisphere.
    const amrex::Real south_weight = amrex::Real(11.5) -
        amrex::Real(12.0) * amrex::Real(349.0) / amrex::Real(365.0);
    const amrex::Real expected_south = south_weight * amrex::Real(0.5) +
        (amrex::Real(1.0) - south_weight) * amrex::Real(0.4);
    EXPECT_NEAR(value_at(*lai, amrex::IntVect(AMREX_D_DECL(0, 0, -1))),
                expected_south, amrex::Real(1.0e-6));

    pp.remove("interpolate_lai");
}

TEST_F(SLMInterfaceTest, SeasonalLaiRejectsLatitudeLayoutMismatch)
{
    ScopedSLMParameterFile parameter_file;
    ScopedThrowOnAbort throw_on_abort;
    amrex::ParmParse pp("slm");
    pp.add("interpolate_lai", true);
    initialize_multilevel(1);

    const amrex::Box one_cell(amrex::IntVect(AMREX_D_DECL(0, 0, 0)),
                              amrex::IntVect(AMREX_D_DECL(0, 0, 0)));
    const amrex::BoxArray bad_boxes(one_cell);
    const amrex::DistributionMapping bad_dm(bad_boxes);
    amrex::MultiFab bad_latitude(bad_boxes, bad_dm, 1, amrex::IntVect(0));
    try {
        land_surface.set_LSM_latitude_input(0, &bad_latitude);
        ADD_FAILURE() << "expected an abort for a latitude layout mismatch";
    } catch (const amrex::RuntimeError& e) {
        EXPECT_NE(std::string(e.what()).find("same 2-D layout"), std::string::npos)
            << e.what();
    }

    pp.remove("interpolate_lai");
}

// Noah-MP uses the calendar year's length in the monthly-coordinate transform.
// The December assertion detects the table-index wrap, while the leap-day
// assertion detects treating every year as 365 days.
TEST_F(SLMInterfaceTest, SeasonalLaiWrapsYearAndUsesLeapYearLength)
{
    ScopedSLMParameterFile parameter_file;
    amrex::ParmParse pp("slm");
    pp.add("interpolate_lai", true);
    initialize_multilevel(1);

    auto& level = *multilevel_states[0];
    set_level_atmosphere(level);
    get_slm_data(land_surface, 0, "vegtype")->setVal(10.0);
    get_slm_data(land_surface, 0, "soiltype")->setVal(1.0);
    const auto* lai = get_slm_data(land_surface, 0, "lai");
    const amrex::IntVect surface(AMREX_D_DECL(0, 0, -1));
    const std::filesystem::path checkpoint = erf_gtest_temp_path("erf_slm_unit_calendar_lai");
    std::filesystem::remove_all(checkpoint);
    std::filesystem::create_directories(checkpoint / "Level_0");

    // 31 December 1970 at noon: interpolate December SAI = 0.4 toward
    // January SAI = 0.3, using Noah-MP's 365-day coordinate.
    const amrex::Real december_31_noon = amrex::Real(364.5 * 86400.0);
    advance_land_level(land_surface, level, 1, december_31_noon - amrex::Real(0.3));
    const amrex::Real december_weight = amrex::Real(12.5) -
        amrex::Real(12.0) * amrex::Real(364.5) / amrex::Real(365.0);
    const amrex::Real expected_december_sai = december_weight * amrex::Real(0.4) +
        (amrex::Real(1.0) - december_weight) * amrex::Real(0.3);
    land_surface.WriteCheckpoint(0, checkpoint.string());
    const auto [december_mw_mx_lo, december_mw_mx_hi] =
        read_checkpoint_range(checkpoint, 0, "mw_mx");
    const amrex::Real expected_december_mw_mx = amrex::Real(0.1) *
        (amrex::Real(0.4) + expected_december_sai);
    EXPECT_NEAR(december_mw_mx_lo, expected_december_mw_mx, amrex::Real(1.0e-6));
    EXPECT_NEAR(december_mw_mx_hi, expected_december_mw_mx, amrex::Real(1.0e-6));

    // 29 February 1972 at noon.  1972-01-01 is 63,072,000 seconds after the
    // Unix epoch and this date is day 59.5 in a 366-day year.
    const amrex::Real leap_year_start = amrex::Real(63072000.0);
    const amrex::Real leap_day_noon = amrex::Real(59.5 * 86400.0);
    advance_land_level(land_surface, level, 1, leap_day_noon - amrex::Real(0.3),
                       1, nullptr, leap_year_start);
    const amrex::Real february_weight = amrex::Real(2.5) -
        amrex::Real(12.0) * amrex::Real(59.5) / amrex::Real(366.0);
    const amrex::Real expected_february_sai = amrex::Real(0.3);
    const amrex::Real expected_february_lai = february_weight * amrex::Real(0.5) +
        (amrex::Real(1.0) - february_weight) * amrex::Real(0.6);
    EXPECT_NEAR(value_at(*lai, surface), expected_february_lai, amrex::Real(1.0e-6));
    land_surface.WriteCheckpoint(0, checkpoint.string());
    const auto [february_mw_mx_lo, february_mw_mx_hi] =
        read_checkpoint_range(checkpoint, 0, "mw_mx");
    const amrex::Real expected_february_mw_mx = amrex::Real(0.1) *
        (expected_february_lai + expected_february_sai);
    EXPECT_NEAR(february_mw_mx_lo, expected_february_mw_mx, amrex::Real(1.0e-6));
    EXPECT_NEAR(february_mw_mx_hi, expected_february_mw_mx, amrex::Real(1.0e-6));
    std::filesystem::remove_all(checkpoint);

    pp.remove("interpolate_lai");
}

TEST_F(SLMInterfaceTest, SeasonalLaiLeavesWaterInputFieldUnchanged)
{
    ScopedSLMParameterFile parameter_file;
    amrex::ParmParse pp("slm");
    pp.add("interpolate_lai", true);
    initialize_multilevel(1);

    auto& level = *multilevel_states[0];
    set_level_atmosphere(level);
    auto* lai = get_slm_data(land_surface, 0, "lai");
    lai->setVal(9.0);
    advance_land_level(land_surface, level, 1, amrex::Real(0.0), 0);

    const amrex::IntVect surface(AMREX_D_DECL(0, 0, -1));
    EXPECT_NEAR(value_at(*lai, surface), amrex::Real(9.0), amrex::Real(1.0e-6));
    pp.remove("interpolate_lai");
}

// Motivation: ISLTYP 17-19 used to fall into the default case, which set sand = clay = -100%
// and made the thermal soil properties wrong.  Categories 8 and 9 follow the STAS table.
TEST_F(SLMInterfaceTest, SoilCategoriesSetSandAndClay)
{
    ScopedSLMParameterFile parameter_file;
    struct SoilCase { int type; amrex::Real sand; amrex::Real clay; };
    const std::vector<SoilCase> cases{
        {1, 92.0, 3.0}, {8, 20.0, 40.0}, {9, 32.0, 34.0}, {16, 0.1, 0.1},
        {17, 20.0, 60.0}, {18, 0.1, 0.1}, {19, 92.0, 3.0}};

    for (const auto& c : cases) {
        initialize_multilevel(2, InitType::WRFInput);
        seed_transfer_state(0, amrex::Real(290.0), amrex::Real(290.0),
                            amrex::Real(0.4), amrex::Real(0.0));
        get_slm_data(land_surface, 0, "soiltype")->setVal(c.type);
        land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                             LSMTransferMode::ProcessedState);

        for (const char* name : {"sand", "clay"}) {
            const amrex::Real expected = (std::string(name) == "sand") ? c.sand : c.clay;
            const auto* mf = get_slm_data(land_surface, 1, name);
            EXPECT_NEAR(mf->min(0), expected, amrex::Real(1.0e-4))
                << name << " min for soil type " << c.type;
            EXPECT_NEAR(mf->max(0), expected, amrex::Real(1.0e-4))
                << name << " max for soil type " << c.type;
        }
    }
}

TEST_F(SLMInterfaceTest, SoilCategoriesOutsideRangeAbortOnLandOnly)
{
    ScopedSLMParameterFile parameter_file;
    ScopedThrowOnAbort throw_on_abort;

    for (const int bad : {0, 20}) {
        initialize_multilevel(2, InitType::WRFInput);
        seed_transfer_state(0, amrex::Real(290.0), amrex::Real(290.0),
                            amrex::Real(0.4), amrex::Real(0.0));
        get_slm_data(land_surface, 0, "soiltype")->setVal(bad);
        try {
            land_surface.Initialize_From_Source(1, 0, amrex::IntVect(2),
                                                 LSMTransferMode::ProcessedState);
            ADD_FAILURE() << "expected an abort for soil category " << bad;
        } catch (const amrex::RuntimeError& e) {
            const std::string msg(e.what());
            EXPECT_NE(msg.find("[1, 19]"), std::string::npos) << msg;
            EXPECT_NE(msg.find("min = " + std::to_string(bad)), std::string::npos) << msg;
        }
    }

    // Water cells (vegetation type 17) with soil type 14 or 0 must not abort
    for (const int water_soil : {14, 0}) {
        initialize_multilevel(2, InitType::WRFInput);
        seed_transfer_state(0, amrex::Real(290.0), amrex::Real(290.0),
                            amrex::Real(0.4), amrex::Real(0.0));
        get_slm_data(land_surface, 0, "vegtype")->setVal(17);
        get_slm_data(land_surface, 0, "soiltype")->setVal(water_soil);
        EXPECT_NO_THROW(land_surface.Initialize_From_Source(
            1, 0, amrex::IntVect(2), LSMTransferMode::ProcessedState))
            << "water cell with soil type " << water_soil;
    }
}


/**
 * Couples level 0 of the fixture to its atmosphere, all of it land, and advances it by
 * nsteps steps of 0.3 s.
 */
void advance_land_level (LandSurface& land_surface, SLMTestState& state, const int nsteps,
                         const amrex::Real time_offset, const int terrain_landmask,
                         const amrex::MultiFab* latitude, const amrex::Real start_time)
{
    const auto lsm_box = get_slm_data(land_surface, 0, "tsurf")->boxArray();
    const auto lsm_dm = get_slm_data(land_surface, 0, "tsurf")->DistributionMap();
    const auto surface_box = make_surface_box_array(lsm_box);

    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::MultiFab>>> sst(1);
    amrex::Vector<amrex::Vector<std::unique_ptr<amrex::iMultiFab>>> landmask(1);
    sst[0].resize(1);
    landmask[0].resize(1);
    sst[0][0] = std::make_unique<amrex::MultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    landmask[0][0] = std::make_unique<amrex::iMultiFab>(surface_box, lsm_dm, 1, amrex::IntVect(0));
    sst[0][0]->setVal(301.0);
    landmask[0][0]->setVal(terrain_landmask);

    amrex::MultiFab precip(surface_box, lsm_dm, 1, amrex::IntVect(0));
    precip.setVal(0.0);

    for (int n = 0; n < nsteps; ++n) {
        land_surface.Update_Lsm_Vars_Lev(0, state.cons, state.uvel, state.vvel);
        land_surface.set_LSM_latitude_input(0, latitude);
        land_surface.set_LSM_terrain_inputs(0, sst, landmask);
        land_surface.set_LSM_precip_input(0, &precip);
        const amrex::Real t = time_offset + amrex::Real(0.3) * (n + 1);
        land_surface.Advance(0, amrex::Real(0.3), t, start_time);
    }
}

/**
 * Gives every soil layer of a level the thickness (DZS) and the depth of its center (ZS) that a
 * wrfinput file holds, as layers of 0.25 m.
 */
void seed_wrfinput_soil_layers (LandSurface& land_surface, const int lev)
{
    auto* thickness = get_slm_data(land_surface, lev, "soil_thickness");
    auto* depth = get_slm_data(land_surface, lev, "node_z");
    for (amrex::MFIter mfi(*thickness); mfi.isValid(); ++mfi) {
        auto dz = thickness->array(mfi);
        auto z = depth->array(mfi);
        amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            dz(i, j, k) = amrex::Real(0.25);
            z(i, j, k) = amrex::Real(0.25) * (amrex::Real(-k) - amrex::Real(0.5));
        });
    }
}

/**
 * Gives level 0 a state the atmosphere can be coupled to: the fixture's sounding, set as in
 * SetUp, on the level's own grid.
 */
void set_level_atmosphere (SLMTestState& state)
{
    state.cons.setVal(1.0);
    state.cons.setVal(amrex::Real(1.0), Rho_comp, 1);
    state.cons.setVal(amrex::Real(300.0), RhoTheta_comp, 1);
    state.cons.setVal(amrex::Real(0.01), RhoQ1_comp, 1);
    state.uvel.setVal(0.1);
    state.vvel.setVal(0.1);
}

/**
 * Starts level 0 of the fixture from a synthetic wrfinput state: the reference atmosphere,
 * grassland on 0.25 m soil layers at 295 K and SMOIS 0.2 m3/m3, with the parameter table.
 */
void seed_wrfinput_level (LandSurface& land_surface, SLMTestState& state)
{
    set_level_atmosphere(state);
    get_slm_data(land_surface, 0, "tsurf")->setVal(295.0);
    get_slm_data(land_surface, 0, "tsoil")->setVal(295.0);
    get_slm_data(land_surface, 0, "wsoil")->setVal(0.2);
    get_slm_data(land_surface, 0, "vegtype")->setVal(10.0);
    get_slm_data(land_surface, 0, "soiltype")->setVal(1.0);
    get_slm_data(land_surface, 0, "lai")->setVal(2.0);
    get_slm_data(land_surface, 0, "veg_frac")->setVal(1.0);
    get_slm_data(land_surface, 0, "veg_frac_min")->setVal(0.0);
    get_slm_data(land_surface, 0, "veg_frac_max")->setVal(0.0);
    seed_wrfinput_soil_layers(land_surface, 0);
}

// Motivation (erf-model/ERF#5555): real.exe can leave SMOIS on land slightly negative. Its
// wetness raised to a fractional power in soil_water made the column's soil state NaN within
// a few steps. SLM now takes such a value as 0, says how many there were, and stays finite.
TEST_F(SLMInterfaceTest, NegativeInitialSoilMoistureIsTakenAsZero)
{
    ScopedSLMParameterFile parameter_file;
    initialize_multilevel(1, InitType::WRFInput);
    auto& level = *multilevel_states[0];
    seed_wrfinput_level(land_surface, level);
    // The top two soil layers and the bottom one (k = -7) of one column
    auto* wsoil = get_slm_data(land_surface, 0, "wsoil");
    const std::vector<amrex::IntVect> seeded{amrex::IntVect(AMREX_D_DECL(1, 0, -1)),
                                             amrex::IntVect(AMREX_D_DECL(1, 0, -2)),
                                             amrex::IntVect(AMREX_D_DECL(1, 0, -7))};
    set_cell_value(*wsoil, seeded[0], amrex::Real(-0.005));
    set_cell_value(*wsoil, seeded[1], amrex::Real(-0.0067));
    set_cell_value(*wsoil, seeded[2], amrex::Real(-0.01));

    testing::internal::CaptureStdout();
    land_surface.Update_Lsm_Vars_Lev(0, level.cons, level.uvel, level.vvel);
    const std::string log = testing::internal::GetCapturedStdout();

    if (amrex::ParallelDescriptor::IOProcessor()) {
        EXPECT_NE(log.find("SMOIS of the initial file is slightly negative in 3 land soil cells"),
                  std::string::npos) << log;
    }
    for (const auto& iv : seeded) {
        EXPECT_EQ(value_at(*wsoil, iv), amrex::Real(0.0)) << iv;
    }

    advance_land_level(land_surface, level, 5);
    EXPECT_GE(wsoil->min(0), amrex::Real(0.0));
    for (const char* name : {"wsoil", "tsoil", "tsurf"}) {
        EXPECT_FALSE(get_slm_data(land_surface, 0, name)->contains_nan()) << name;
    }
}

// Motivation (erf-model/ERF#5555): only round-off is taken as 0. A SMOIS that is not a
// volumetric water content (a fill value, a broken field) and a TSLB that is not a soil
// temperature stop the run at the start, naming the field.
TEST_F(SLMInterfaceTest, InitialSoilStateOutsideRangeStops)
{
    ScopedSLMParameterFile parameter_file;
    ScopedThrowOnAbort throw_on_abort;
    struct Case { const char* field; amrex::Real value; const char* expect; };
    const Case cases[] = {
        {"wsoil", std::numeric_limits<amrex::Real>::quiet_NaN(),
         "SMOIS of the initial file is not a soil moisture in 1 land soil cells of level 0 "
         "(none of them finite"},
        {"wsoil", -1.0, "SMOIS of the initial file is not a soil moisture in 1 land soil cells "
                        "of level 0 (from -1 to -1 m3/m3)"},
        {"wsoil", -0.0101, "SMOIS of the initial file is not a soil moisture in 1"},
        {"wsoil", 1.5, "SMOIS of the initial file is not a soil moisture in 1 land soil cells "
                       "of level 0 (from 1.5 to 1.5 m3/m3)"},
        {"wsoil", lsm_undefined, "SMOIS of the initial file is not a soil moisture in 1"},
        {"tsoil", std::numeric_limits<amrex::Real>::quiet_NaN(),
         "TSLB of the initial file is not a soil temperature in 1"},
        {"tsoil", 400.0, "TSLB of the initial file is not a soil temperature in 1 land soil cells "
                         "of level 0 (from 400 to 400 K)"},
    };
    for (const Case& c : cases) {
        initialize_multilevel(1, InitType::WRFInput);
        auto& level = *multilevel_states[0];
        seed_wrfinput_level(land_surface, level);
        set_cell_value(*get_slm_data(land_surface, 0, c.field),
                       amrex::IntVect(AMREX_D_DECL(0, 1, -3)), c.value);
        try {
            land_surface.Update_Lsm_Vars_Lev(0, level.cons, level.uvel, level.vvel);
            ADD_FAILURE() << "expected an abort for " << c.field << " = " << c.value;
        } catch (const amrex::RuntimeError& e) {
            EXPECT_NE(std::string(e.what()).find(c.expect), std::string::npos)
                << c.field << " = " << c.value << ": " << e.what();
        }
    }
}

// Motivation (erf-model/ERF#5555): the solve of soil_water kept every layer but the bottom
// one non-negative, so a negative bottom wetness reached the heat capacity, the drainage and
// the output. It is now kept non-negative like the others.
TEST_F(SLMInterfaceTest, BottomSoilLayerStaysNonNegative)
{
    ScopedSLMParameterFile parameter_file;
    initialize_multilevel(1, InitType::WRFInput);
    auto& level = *multilevel_states[0];
    seed_wrfinput_level(land_surface, level);
    advance_land_level(land_surface, level, 1);

    auto* wsoil = get_slm_data(land_surface, 0, "wsoil");
    const amrex::IntVect bottom(AMREX_D_DECL(1, 1, -7));
    set_cell_value(*wsoil, bottom, amrex::Real(-0.004));
    advance_land_level(land_surface, level, 1);
    EXPECT_GE(value_at(*wsoil, bottom), amrex::Real(0.0));
    EXPECT_FALSE(wsoil->contains_nan());
}

// Motivation (erf-model/ERF#5554): a NaN soil state made the Newton step of the ground skin
// temperature NaN, which the limit on the step turned into +5 K per iteration, and the device
// assert meant to catch it does nothing in a GPU release build. A soil state that turns NaN
// during the run now stops it at the start of the next step, naming the cell, before any
// kernel reads it.
TEST_F(SLMInterfaceTest, NonFiniteSoilStateStopsWithTheCell)
{
    ScopedThrowOnAbort throw_on_abort;
    advance_land_level(land_surface, *state, 1);
    ASSERT_FALSE(get_slm_data(land_surface, 0, "tsurf")->contains_nan());

    set_cell_value(*get_slm_data(land_surface, 0, "tsoil"),
                   amrex::IntVect(AMREX_D_DECL(1, 1, -1)),
                   std::numeric_limits<amrex::Real>::quiet_NaN());
    try {
        advance_land_level(land_surface, *state, 1);
        ADD_FAILURE() << "expected an abort for a NaN soil temperature";
    } catch (const amrex::RuntimeError& e) {
        const std::string msg(e.what());
        EXPECT_NE(msg.find("the soil state is not finite at level 0, cell (i, j, k) = (1, 1, -1)"),
                  std::string::npos) << msg;
    }
}

// Motivation (erf-model/ERF#5554): the check inside the Newton loop stays as the backstop for
// a balance that turns NaN from the air above a finite soil column.
TEST_F(SLMInterfaceTest, NonFiniteGroundBalanceStopsWithTheCell)
{
    ScopedThrowOnAbort throw_on_abort;
    advance_land_level(land_surface, *state, 1);
    ASSERT_FALSE(get_slm_data(land_surface, 0, "tsurf")->contains_nan());

    set_cell_value(state->cons, amrex::IntVect(AMREX_D_DECL(1, 1, 0)),
                   std::numeric_limits<amrex::Real>::quiet_NaN());
    try {
        advance_land_level(land_surface, *state, 1);
        ADD_FAILURE() << "expected an abort for a NaN reference-level air temperature";
    } catch (const amrex::RuntimeError& e) {
        const std::string msg(e.what());
        EXPECT_NE(msg.find("the ground energy balance is not finite at level 0, "
                           "cell (i, j) = (1, 1)"), std::string::npos) << msg;
    }
}

} // namespace
