#include "ERF_MoistureTags.H"

#include <AMReX_ParmParse.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include <fstream>
#include <sstream>

using namespace amrex;

namespace {

// The plot names of the surface accumulations, in the order of MoistureTagAccum, as ERF
// names the scheme's own
const char* const accum_kind_names[MoistureTagAccum::NumKinds] =
    {"rain_accum", "snow_accum", "graupel_accum", "precip_accum"};

bool valid_tag_name (const std::string& name)
{
    if (name.empty()) { return false; }
    for (const char c : name) {
        const bool ok = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
                        (c >= '0' && c <= '9') || c == '_';
        if (!ok) { return false; }
    }
    return true;
}

// Boxes given as xlo ylo zlo xhi yhi zhi, six numbers per box
Vector<RealBox> read_boxes (ParmParse& pp, const std::string& key, const std::string& tag)
{
    Vector<Real> v;
    pp.queryarr(key.c_str(), v);
    if (v.size() % 6 != 0) {
        Abort("erf.moisture_tags." + tag + "." + key + " takes six numbers per box "
              "(xlo ylo zlo xhi yhi zhi), not " + std::to_string(v.size()));
    }
    Vector<RealBox> boxes;
    for (int b = 0; b < static_cast<int>(v.size()) / 6; ++b) {
        const Real* p = &v[6*b];
        if (!(p[0] <= p[3] && p[1] <= p[4] && p[2] <= p[5])) {
            Abort("erf.moisture_tags." + tag + "." + key + ": box " + std::to_string(b) +
                  " has a low corner above its high corner");
        }
        boxes.push_back(RealBox(p[0], p[1], p[2], p[3], p[4], p[5]));
    }
    return boxes;
}

// A region of the domain: a box, or the band along the non-periodic lateral boundaries.
// Held by value in device kernels.
struct TagRegion {
    bool band = false;
    Real lo[3] = {0,0,0};
    Real hi[3] = {0,0,0};
    // band: which sides are in it, and how far in from the domain's sides it reaches
    bool side[4] = {false,false,false,false};   // xlo, xhi, ylo, yhi
    Real width[2] = {0,0};

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool contains (Real x, Real y, Real z) const noexcept
    {
        if (band) {
            return (side[0] && x < lo[0] + width[0]) || (side[1] && x > hi[0] - width[0]) ||
                   (side[2] && y < lo[1] + width[1]) || (side[3] && y > hi[1] - width[1]);
        }
        return x >= lo[0] && x <= hi[0] && y >= lo[1] && y <= hi[1] && z >= lo[2] && z <= hi[2];
    }
};

TagRegion box_region (const RealBox& rb)
{
    TagRegion r;
    for (int d = 0; d < 3; ++d) { r.lo[d] = rb.lo(d); r.hi[d] = rb.hi(d); }
    return r;
}

// Give the water of the cells of the region the label of tag set kl, taking it from the
// others (relabel), or take the label of tag set kl from it (!relabel)
void label_region (MultiFab& cons, const Geometry& geom, const MultiFab* z_cc,
                   const MoistureTagLayout& layout, const TagRegion& region,
                   const int kl, const bool relabel)
{
    const MoistureTagLayout L = layout;
    const TagRegion R = region;
    const auto plo = geom.ProbLoArray();
    const auto dx  = geom.CellSizeArray();
    const bool have_z = (z_cc != nullptr);
    for (MFIter mfi(cons, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> s = cons.array(mfi);
        const Array4<const Real> zc = have_z ? z_cc->const_array(mfi) : Array4<const Real>{};
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real x = plo[0] + (Real(i) + Real(0.5)) * dx[0];
            const Real y = plo[1] + (Real(j) + Real(0.5)) * dx[1];
            const Real z = have_z ? zc(i,j,k) : plo[2] + (Real(k) + Real(0.5)) * dx[2];
            if (!R.contains(x,y,z)) { return; }
            for (int sp = 0; sp < L.n_species; ++sp) {
                if (relabel) {
                    for (int kk = 0; kk < L.n_tags; ++kk) {
                        s(i,j,k,L.tag_comp(kk,sp)) = (kk == kl) ? s(i,j,k,L.parent_comp[sp]) : Real(0);
                    }
                } else {
                    s(i,j,k,L.tag_comp(kl,sp)) = Real(0);
                }
            }
        });
    }
}

} // namespace

std::unique_ptr<MoistureTags>
MoistureTags::create_from_inputs ()
{
    ParmParse pp("erf.moisture_tags");
    Vector<std::string> names;
    pp.queryarr("names", names);
    if (names.empty()) { return nullptr; }

    auto tags = std::make_unique<MoistureTags>();
    for (int k = 0; k < static_cast<int>(names.size()); ++k) {
        const std::string& name = names[k];
        if (!valid_tag_name(name)) {
            Abort("erf.moisture_tags.names: \"" + name + "\" is not a valid tag name "
                  "(letters, digits and _ only)");
        }
        for (int kk = 0; kk < k; ++kk) {
            if (names[kk] == name) {
                Abort("erf.moisture_tags.names: \"" + name + "\" is given twice");
            }
        }

        TagSet t;
        t.name = name;
        ParmParse ppt("erf.moisture_tags." + name);
        ppt.query("initial", t.initial);
        ppt.query("boundary_inflow", t.boundary_inflow);
        ppt.query("boundary_width", t.boundary_width);
        t.source_boxes = read_boxes(ppt, "source_boxes", name);
        t.sink_boxes   = read_boxes(ppt, "sink_boxes", name);

        // The surface whose evaporation takes this tag
        std::string surface = "none";
        ppt.query("surface", surface);
        if      (surface == "none")  { t.surface = surface_none; }
        else if (surface == "all")   { t.surface = surface_all; }
        else if (surface == "land")  { t.surface = surface_land; }
        else if (surface == "water") { t.surface = surface_water; }
        else {
            Abort("erf.moisture_tags." + name + ".surface must be none, all, land or water, not \"" +
                  surface + "\"");
        }
        Vector<Real> sb;
        ppt.queryarr("surface_boxes", sb);
        if (sb.size() % 4 != 0) {
            Abort("erf.moisture_tags." + name + ".surface_boxes takes four numbers per box "
                  "(xlo ylo xhi yhi), not " + std::to_string(sb.size()));
        }
        for (int b = 0; b < static_cast<int>(sb.size()) / 4; ++b) {
            const Real* q = &sb[4*b];
            if (!(q[0] <= q[2] && q[1] <= q[3])) {
                Abort("erf.moisture_tags." + name + ".surface_boxes: box " + std::to_string(b) +
                      " has a low corner above its high corner");
            }
            t.surface_boxes.push_back(RealBox(q[0], q[1], Real(0), q[2], q[3], Real(0)));
        }
        // Boxes alone mean all the surface within them
        if (!t.surface_boxes.empty() && t.surface == surface_none) { t.surface = surface_all; }

        if (t.initial) {
            if (tags->m_initial_tag >= 0) {
                Abort("erf.moisture_tags: both " + tags->m_tags[tags->m_initial_tag].name + " and " +
                      name + " set initial = true; the initial water can carry one tag only");
            }
            tags->m_initial_tag = k;
        }
        if (t.boundary_inflow) {
            if (tags->m_boundary_tag >= 0) {
                Abort("erf.moisture_tags: both " + tags->m_tags[tags->m_boundary_tag].name + " and " +
                      name + " set boundary_inflow = true; the inflowing water can carry one tag only");
            }
            tags->m_boundary_tag = k;
        } else if (t.boundary_width >= 0) {
            Abort("erf.moisture_tags." + name + ".boundary_width is given but " + name +
                  " does not set boundary_inflow = true");
        }
        if (!t.initial && !t.boundary_inflow && t.source_boxes.empty() && t.surface == surface_none) {
            Print() << "WARNING: moisture tag " << name << " has no source of tagged water "
                    << "(initial, boundary_inflow, source_boxes or surface); it will stay zero" << std::endl;
        }
        tags->m_tags.push_back(t);
    }

    // The surface regions, in the order of the names: where they overlap, the last one wins
    Vector<SurfaceRegion> regions;
    for (int k = 0; k < tags->n_tags(); ++k) {
        const TagSet& t = tags->m_tags[k];
        if (t.surface == surface_none) { continue; }
        if (t.surface == surface_land || t.surface == surface_water) { tags->m_surface_needs_lmask = true; }
        SurfaceRegion r;
        r.tag  = k;
        r.kind = t.surface;
        if (t.surface_boxes.empty()) {
            regions.push_back(r);
        } else {
            r.box = true;
            for (const RealBox& rb : t.surface_boxes) {
                r.lo[0] = rb.lo(0); r.lo[1] = rb.lo(1);
                r.hi[0] = rb.hi(0); r.hi[1] = rb.hi(1);
                regions.push_back(r);
            }
        }
    }
    tags->m_surface_regions.resize(regions.size());
    Gpu::copy(Gpu::hostToDevice, regions.begin(), regions.end(), tags->m_surface_regions.begin());
    return tags;
}

MoistureTagLayout
MoistureTags::make_layout (const MoistureComponentIndices& mi, const int first_comp)
{
    // The mass mixing ratios of the scheme, in a fixed order; number concentrations are not tagged
    const std::pair<int,const char*> species[] = {
        {mi.qv, "qv"}, {mi.qc, "qc"}, {mi.qi, "qi"}, {mi.qr, "qr"}, {mi.qs, "qs"}, {mi.qg, "qg"}
    };

    m_layout = MoistureTagLayout{};
    m_species_names.clear();
    for (const auto& sp : species) {
        if (sp.first >= RhoQ1_comp) {
            m_layout.parent_comp[m_layout.n_species] = sp.first;
            m_species_names.push_back(sp.second);
            ++m_layout.n_species;
        }
    }
    if (m_layout.n_species == 0) {
        Abort("erf.moisture_tags needs a moisture model with water species (erf.moisture_model)");
    }
    m_layout.n_tags     = n_tags();
    m_layout.first_comp = first_comp;
    return m_layout;
}

void
MoistureTags::set_moisture_model (const MoistureType a_type)
{
    m_accum_kinds.clear();
    if (a_type == MoistureType::Kessler) {
        m_accum_kinds = {MoistureTagAccum::rain};
    } else if (a_type == MoistureType::WSM6) {
        m_accum_kinds = {MoistureTagAccum::rain, MoistureTagAccum::snow,
                         MoistureTagAccum::graupel, MoistureTagAccum::precip};
    }
}

void
MoistureTags::check_supported (const SolverChoice& sc) const
{
    // The moisture models that move tagged water between species with the water
    if (sc.moisture_type != MoistureType::MoistNoCondensation &&
        sc.moisture_type != MoistureType::Kessler &&
        sc.moisture_type != MoistureType::Kessler_NoRain &&
        sc.moisture_type != MoistureType::WSM6) {
        Abort("erf.moisture_tags works only with erf.moisture_model = MoistNoCondensation, Kessler, "
              "Kessler_NoRain or WSM6 for now: the other moisture models do not yet move tagged "
              "water between species");
    }
    if (SolverChoice::terrain_type == TerrainType::EB) {
        Abort("erf.moisture_tags does not work with embedded boundaries (erf.terrain_type = EB) yet");
    }
    if (sc.diffChoice.n_qstate_nonmoist > 0) {
        Abort("erf.moisture_tags does not work with moisture models that carry non-water species");
    }
    // Vertical mixing the tags do not follow yet: the water vapor would get fluxes its tags miss
    for (const TurbChoice& tc : sc.turbChoice) {
        if (tc.uses_moisture_countergradient()) {
            Abort("erf.moisture_tags does not work with the MRF countergradient moisture flux yet");
        }
        if (tc.pbl_owns_vertical_mixing() || tc.uses_native_shoc()) {
            Abort("erf.moisture_tags does not work with a PBL scheme that mixes the moisture itself "
                  "(MYNN-EDMF, SHOC) yet");
        }
    }
    if (SolverChoice::terrain_type == TerrainType::ImmersedForcing ||
        SolverChoice::buildings_type == BuildingsType::ImmersedForcing) {
        Abort("erf.moisture_tags does not work with immersed forcing yet");
    }
    if (sc.use_rotate_surface_flux) {
        Abort("erf.moisture_tags does not work with erf.use_rotate_surface_flux yet");
    }
}

void
MoistureTags::check_surface_layers (const bool zlo, const bool other) const
{
    if (other) {
        Abort("erf.moisture_tags works only with a surface layer at zlo, not on other faces: "
              "the tags would miss the water vapor flux through those");
    }
    if (has_surface_source() && !zlo) {
        Abort("erf.moisture_tags: a tag set with surface (or surface_boxes) needs "
              "zlo.type = \"surface_layer\", which gives the evaporation it labels");
    }
}

void
MoistureTags::set_boundary_width (const int default_width)
{
    m_boundary_width = 0;
    if (m_boundary_tag >= 0) {
        const int w = m_tags[m_boundary_tag].boundary_width;
        m_boundary_width = (w >= 0) ? w : default_width;
    }
}

void
MoistureTags::print_summary () const
{
    Print() << "Moisture tags (" << n_tags() << " set(s) of " << m_layout.n_species
            << " species, components " << m_layout.first_comp << " to "
            << m_layout.first_comp + m_layout.n_comps() - 1 << "):" << std::endl;
    for (int k = 0; k < n_tags(); ++k) {
        const TagSet& t = m_tags[k];
        Print() << "  " << t.name << ":";
        if (t.initial) { Print() << " initial water;"; }
        if (t.boundary_inflow) {
            Print() << " lateral inflow (boundary band of " << m_boundary_width << " cells);";
        }
        if (!t.source_boxes.empty()) { Print() << " " << t.source_boxes.size() << " source box(es);"; }
        if (!t.sink_boxes.empty()) { Print() << " " << t.sink_boxes.size() << " sink box(es);"; }
        if (t.surface != surface_none) {
            const char* kind[] = {"", "all", "land", "water"};
            Print() << " evaporation from the surface (" << kind[t.surface] << ")";
            if (!t.surface_boxes.empty()) { Print() << " in " << t.surface_boxes.size() << " box(es)"; }
            Print() << ";";
        }
        Print() << std::endl;
    }
}

void
MoistureTags::initialize (MultiFab& cons, const Geometry& geom,
                          const Geometry& geom0, const MultiFab* z_cc) const
{
    const MoistureTagLayout L = m_layout;
    const int k0 = m_initial_tag;
    for (MFIter mfi(cons, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> s = cons.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            for (int sp = 0; sp < L.n_species; ++sp) {
                for (int kk = 0; kk < L.n_tags; ++kk) {
                    s(i,j,k,L.tag_comp(kk,sp)) = (kk == k0) ? s(i,j,k,L.parent_comp[sp]) : Real(0);
                }
            }
        });
    }
    apply_sources_and_sinks(cons, geom, geom0, z_cc);
}

void
MoistureTags::apply_sources_and_sinks (MultiFab& cons, const Geometry& geom,
                                       const Geometry& geom0, const MultiFab* z_cc) const
{
    // The band along the non-periodic lateral boundaries, which the inflow tag labels
    if (m_boundary_tag >= 0 && m_boundary_width > 0) {
        TagRegion band;
        band.band = true;
        for (int d = 0; d < 3; ++d) { band.lo[d] = geom0.ProbLo(d); band.hi[d] = geom0.ProbHi(d); }
        band.side[0] = band.side[1] = !geom0.isPeriodic(0);
        band.side[2] = band.side[3] = !geom0.isPeriodic(1);
        band.width[0] = m_boundary_width * geom0.CellSize(0);
        band.width[1] = m_boundary_width * geom0.CellSize(1);
        label_region(cons, geom, z_cc, m_layout, band, m_boundary_tag, true);
    }

    // Then each tag set's source and sink boxes, in the order of erf.moisture_tags.names
    for (int kt = 0; kt < n_tags(); ++kt) {
        for (const RealBox& rb : m_tags[kt].source_boxes) {
            label_region(cons, geom, z_cc, m_layout, box_region(rb), kt, true);
        }
        for (const RealBox& rb : m_tags[kt].sink_boxes) {
            label_region(cons, geom, z_cc, m_layout, box_region(rb), kt, false);
        }
    }
}

void
MoistureTags::split_surface_moisture_flux (MultiFab& q1fx3, const MultiFab& cons,
                                           const iMultiFab* lmask, const Geometry& geom) const
{
    AMREX_ALWAYS_ASSERT(q1fx3.nComp() >= 1 + n_tags());
    AMREX_ALWAYS_ASSERT(q1fx3.size() == cons.size() && q1fx3.DistributionMap() == cons.DistributionMap());
    if (m_surface_needs_lmask) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(lmask != nullptr && lmask->size() == cons.size() &&
                                         lmask->DistributionMap() == cons.DistributionMap(),
            "erf.moisture_tags: surface = land or water needs the land mask of the level");
    }

    const MoistureTagLayout L = m_layout;
    int sqv = -1;
    for (int sp = 0; sp < L.n_species; ++sp) {
        if (L.parent_comp[sp] == RhoQ1_comp) { sqv = sp; }
    }
    AMREX_ALWAYS_ASSERT(sqv >= 0);

    const SurfaceRegion* regions = m_surface_regions.data();
    const int nregions = static_cast<int>(m_surface_regions.size());
    const auto plo = geom.ProbLoArray();
    const auto dx  = geom.CellSizeArray();
    const int klo  = geom.Domain().smallEnd(2);
    const bool use_lmask = m_surface_needs_lmask;

    for (MFIter mfi(q1fx3); mfi.isValid(); ++mfi) {
        Box slab = mfi.validbox();
        if (slab.smallEnd(2) > klo) { continue; }
        slab.setSmall(2, klo);
        slab.setBig(2, klo);
        const Array4<Real> fx = q1fx3.array(mfi);
        const Array4<const Real> s = cons.const_array(mfi);
        const Array4<const int> lm = use_lmask ? lmask->const_array(mfi) : Array4<const int>{};
        ParallelFor(slab, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real E = fx(i,j,k,0);
            if (E > Real(0)) {
                // Evaporation: all of it to the tag set whose surface holds the column
                const Real x = plo[0] + (Real(i) + Real(0.5)) * dx[0];
                const Real y = plo[1] + (Real(j) + Real(0.5)) * dx[1];
                int owner = -1;
                for (int r = 0; r < nregions; ++r) {
                    const SurfaceRegion& R = regions[r];
                    if (R.box && !(x >= R.lo[0] && x <= R.hi[0] && y >= R.lo[1] && y <= R.hi[1])) { continue; }
                    if (R.kind == surface_land  && !(use_lmask && lm(i,j,0) == 1)) { continue; }
                    if (R.kind == surface_water && !(use_lmask && lm(i,j,0) == 0)) { continue; }
                    owner = R.tag;
                }
                for (int kk = 0; kk < L.n_tags; ++kk) {
                    fx(i,j,k,1+kk) = (kk == owner) ? E : Real(0);
                }
            } else {
                // Dew: each tag set gives up its share of the vapor of the lowest cell
                const Real qv = s(i,j,k,RhoQ1_comp);
                for (int kk = 0; kk < L.n_tags; ++kk) {
                    Real f = moisture_tag_fraction(s(i,j,k,L.tag_comp(kk,sqv)), qv);
                    if (f < Real(0)) { f = Real(0); }
                    fx(i,j,k,1+kk) = E * f;
                }
            }
        });
    }
}

Vector<std::string>
MoistureTags::plot_var_names () const
{
    Vector<std::string> names;
    for (int k = 0; k < n_tags(); ++k) {
        for (int sp = 0; sp < m_layout.n_species; ++sp) {
            names.push_back("tr_" + m_species_names[sp] + "_" + m_tags[k].name);
        }
    }
    for (int k = 0; k < n_tags(); ++k) {
        for (const int kind : m_accum_kinds) {
            names.push_back(std::string("tr_") + accum_kind_names[kind] + "_" + m_tags[k].name);
        }
    }
    return names;
}

bool
MoistureTags::accum_plot_var (const std::string& a_name, int& a_kind, int& a_tag) const
{
    for (int k = 0; k < n_tags(); ++k) {
        for (const int kind : m_accum_kinds) {
            if (a_name == std::string("tr_") + accum_kind_names[kind] + "_" + m_tags[k].name) {
                a_kind = kind;
                a_tag  = k;
                return true;
            }
        }
    }
    return false;
}

bool
MoistureTags::fill_plot_var (const std::string& a_name, const MultiFab& cons,
                             MultiFab& dst, const int dcomp) const
{
    int tc = -1;
    for (int k = 0; k < n_tags() && tc < 0; ++k) {
        for (int sp = 0; sp < m_layout.n_species; ++sp) {
            if (a_name == "tr_" + m_species_names[sp] + "_" + m_tags[k].name) {
                tc = m_layout.tag_comp(k,sp);
                break;
            }
        }
    }
    if (tc < 0) { return false; }

    for (MFIter mfi(dst, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> d = dst.array(mfi);
        const Array4<const Real> s = cons.const_array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            d(i,j,k,dcomp) = s(i,j,k,tc) / s(i,j,k,Rho_comp);
        });
    }
    return true;
}

void
MoistureTags::write_checkpoint_layout (const std::string& checkpoint_dir) const
{
    if (!ParallelDescriptor::IOProcessor()) { return; }
    std::ofstream out(checkpoint_dir + "/MoistureTagLayout");
    out << "ntags " << n_tags() << "\n" << "nspecies " << m_layout.n_species << "\n";
    for (const TagSet& t : m_tags) { out << t.name << "\n"; }
}

void
MoistureTags::check_checkpoint_layout (const std::string& checkpoint_dir, const MoistureTags* tags)
{
    // What the checkpoint was written with, as one line for the message
    int ok = 1;
    std::string written, wanted;
    if (ParallelDescriptor::IOProcessor()) {
        std::ifstream in(checkpoint_dir + "/MoistureTagLayout");
        std::ostringstream w;
        int ntags = 0, nspecies = 0;
        Vector<std::string> names;
        if (in) {
            std::string key;
            in >> key >> ntags >> key >> nspecies;
            for (int k = 0; k < ntags; ++k) { std::string n; in >> n; names.push_back(n); }
        }
        w << ntags << " tag set(s)";
        for (const auto& n : names) { w << " " << n; }
        written = w.str();

        std::ostringstream c;
        const int nt = tags ? tags->n_tags() : 0;
        c << nt << " tag set(s)";
        for (int k = 0; k < nt; ++k) { c << " " << tags->name(k); }
        wanted = c.str();

        const bool same = (written == wanted) &&
                          (nt == 0 || nspecies == tags->layout().n_species);
        ok = same ? 1 : 0;
    }
    ParallelDescriptor::Bcast(&ok, 1, ParallelDescriptor::IOProcessorNumber());
    if (!ok) {
        Abort("Checkpoint " + checkpoint_dir + " was written with moisture tags (" + written +
              ") that differ from erf.moisture_tags (" + wanted + "); restart with the same tags");
    }
}

void
LimitMoistureTags (MultiFab& cons, const MoistureTagLayout& layout)
{
    if (!layout.active()) { return; }
    const MoistureTagLayout L = layout;
    for (MFIter mfi(cons, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real> s = cons.array(mfi);
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            for (int sp = 0; sp < L.n_species; ++sp) {
                const Real q = amrex::max(s(i,j,k,L.parent_comp[sp]), Real(0));
                Real sum = Real(0);
                for (int kk = 0; kk < L.n_tags; ++kk) {
                    const int n = L.tag_comp(kk,sp);
                    s(i,j,k,n) = amrex::Clamp(s(i,j,k,n), Real(0), q);
                    sum += s(i,j,k,n);
                }
                if (sum > q) {
                    const Real scale = q / sum;
                    for (int kk = 0; kk < L.n_tags; ++kk) { s(i,j,k,L.tag_comp(kk,sp)) *= scale; }
                }
            }
        });
    }
}
