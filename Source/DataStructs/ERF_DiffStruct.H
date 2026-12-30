#ifndef ERF_DIFF_STRUCT_H_
#define ERF_DIFF_STRUCT_H_

#include <string>
#include <iostream>

#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Gpu.H>

#include "ERF_IndexDefines.H"
#include "ERF_NumericalConstants.H"

/**
 * @brief Molecular diffusion model used for transport coefficients.
 */
enum struct MolecDiffType {
    None, Constant, ConstantAlpha
};

/**
 * Container holding diffusion-related choices
 */

struct DiffChoice {
  public:
    /**
     * @brief Read diffusion options from the input parameter database.
     * @param pp_prefix ParmParse prefix for the ERF input namespace.
     */
    void init_params (std::string pp_prefix)
    {
        amrex::ParmParse pp(pp_prefix);

        static std::string molec_diff_type_string = "None";
        pp.queryAdd("molec_diff_type",molec_diff_type_string);

        if (!molec_diff_type_string.compare("Constant")) {
            molec_diff_type = MolecDiffType::Constant;
        } else if (!molec_diff_type_string.compare("ConstantAlpha")) {
            molec_diff_type = MolecDiffType::ConstantAlpha;
        } else if (!molec_diff_type_string.compare("None")) {
            molec_diff_type = MolecDiffType::None;
        } else {
            amrex::Error("Don't know this molec_diff_type");
        }

        if (molec_diff_type != MolecDiffType::None) {
            pp.queryAdd("alpha_T", alpha_T);
            pp.queryAdd("alpha_C", alpha_C);
            pp.queryAdd("dynamic_viscosity", dynamic_viscosity);
            pp.queryAdd("rho0_trans", rho0_trans);
            pp.queryAdd("eb_diff_constraint_x", eb_diff_constraint_x);
            pp.queryAdd("eb_diff_constraint_y", eb_diff_constraint_y);
            pp.queryAdd("eb_diff_constraint_z", eb_diff_constraint_z);
        }

        // Compute relevant forms of diffusion parameters
        rhoAlpha_T = rho0_trans * alpha_T;
        rhoAlpha_C = rho0_trans * alpha_C;

        if (molec_diff_type == MolecDiffType::ConstantAlpha) {
            amrex::Print() << "Using constant kinematic diffusion coefficients" << std::endl;
            amrex::Print() << "  momentum : " << dynamic_viscosity/rho0_trans << " m^2/s" << std::endl;
            amrex::Print() << "  temperature : " << alpha_T << " m^2/s" << std::endl;
            amrex::Print() << "  scalar : " << alpha_C << " m^2/s" << std::endl;
        }
        else if (molec_diff_type == MolecDiffType::Constant) {
            amrex::Print() << "Using constant dynamic diffusion coefficients" << std::endl;
            amrex::Print() << "  momentum : " << dynamic_viscosity << " kg/(m-s)" << std::endl;
            amrex::Print() << "  temperature : " << rhoAlpha_T << " kg/(m-s)" << std::endl;
            amrex::Print() << "  scalar : " << rhoAlpha_C << " kg/(m-s)" << std::endl;
        }

    }

    /**
     * @brief Print the configured diffusion options.
     */
    void display ()
    {
        amrex::Print() << "Diffusion choices: " << std::endl;
        amrex::Print() << "    rho0_trans              : " << rho0_trans << std::endl;
        amrex::Print() << "    alpha_T                 : " << alpha_T << std::endl;
        amrex::Print() << "    alpha_C                 : " << alpha_C << std::endl;
        amrex::Print() << "    dynamic_viscosity       : " << dynamic_viscosity << std::endl;

        if (molec_diff_type == MolecDiffType::Constant) {
            amrex::Print() << "Using constant molecular diffusivity (relevant for DNS)" << std::endl;
        } else if (molec_diff_type == MolecDiffType::None) {
            amrex::Print() << "Not using any molecular diffusivity, i.e. using the modeled turbulent diffusivity"
            << std::endl;
        }
    }

    // Molecular transport model
    MolecDiffType molec_diff_type = MolecDiffType::Constant;

    // Diffusive/viscous coefficients [m2/s]
    amrex::Real alpha_T = zero;
    amrex::Real alpha_C = zero;

    // Density for computation of rhoAlpha (which is assumed constant) [kg/m3]
    amrex::Real rho0_trans = one;

    // Dynamic diffusion coefficients [kg/(m-s)]
    amrex::Real rhoAlpha_T = zero;
    amrex::Real rhoAlpha_C = zero;
    amrex::Real dynamic_viscosity = zero;
    bool eb_diff_constraint_x = false;
    bool eb_diff_constraint_y = false;
    bool eb_diff_constraint_z = false;

    // Number of water (moist) species in the conserved state, starting at RhoQ1_comp.
    // Set from Microphysics::Get_Qstate_Moist_Size() once the microphysics model exists;
    // any non-water species a model carries are packed directly after these, and the
    // moisture tags (erf.moisture_tags, see ERF_MoistureTagLayout.H) after those.
    int n_qstate_moist = NMOIST_max;
    int n_qstate_nonmoist = 0;
    int n_qstate_tags = 0;
    // The tags come in sets of tag_n_species, one per water species; the water vapor's is
    // species tag_qv_species of each set (-1 if not tagged)
    int tag_n_species = 0;
    int tag_qv_species = -1;
    amrex::GpuArray<bool, NVAR_max - RhoQ1_comp> qstate_is_diagnostic{};

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool host_transports (int n) const noexcept
    {
        AMREX_ASSERT(n >= 0 && n < NVAR_max);
        return n < RhoQ1_comp || !qstate_is_diagnostic[n - RhoQ1_comp];
    }

    //! Whether conserved component n is a moisture tag
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool is_moisture_tag (int n) const noexcept
    {
        const int first = RhoQ1_comp + n_qstate_moist + n_qstate_nonmoist;
        return n >= first && n < first + n_qstate_tags;
    }

    //! The tag set of conserved component n if it is a tag of the water vapor, else -1
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int qv_tag_set (int n) const noexcept
    {
        if (!is_moisture_tag(n) || tag_qv_species < 0) { return -1; }
        const int off = n - (RhoQ1_comp + n_qstate_moist + n_qstate_nonmoist);
        return (off % tag_n_species == tag_qv_species) ? off / tag_n_species : -1;
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool implicit_q (int n) const noexcept
    {
        return n >= RhoQ1_comp &&
               n < RhoQ1_comp + n_qstate_moist + n_qstate_nonmoist + n_qstate_tags &&
               host_transports(n);
    }
};

/**
 * @var DiffChoice::molec_diff_type
 * @brief Selected molecular transport model.
 * @var DiffChoice::alpha_T
 * @brief Kinematic temperature diffusivity [m2/s].
 * @var DiffChoice::alpha_C
 * @brief Kinematic scalar diffusivity [m2/s].
 * @var DiffChoice::rho0_trans
 * @brief Reference density used to compute dynamic diffusion coefficients [kg/m3].
 * @var DiffChoice::rhoAlpha_T
 * @brief Dynamic temperature diffusion coefficient [kg/(m-s)].
 * @var DiffChoice::rhoAlpha_C
 * @brief Dynamic scalar diffusion coefficient [kg/(m-s)].
 * @var DiffChoice::dynamic_viscosity
 * @brief Dynamic viscosity for momentum diffusion [kg/(m-s)].
 * @var DiffChoice::eb_diff_constraint_x
 * @brief Whether to constrain EB diffusion in the x direction.
 * @var DiffChoice::eb_diff_constraint_y
 * @brief Whether to constrain EB diffusion in the y direction.
 * @var DiffChoice::eb_diff_constraint_z
 * @brief Whether to constrain EB diffusion in the z direction.
 * @var DiffChoice::n_qstate_moist
 * @brief Number of water-related conserved components starting at RhoQ1_comp,
 *        retaining their water-species molecular-diffusion coefficients.
 */
#endif
