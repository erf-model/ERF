#ifndef ERF_PROB_H_
#define ERF_PROB_H_

#include <string>

#include "AMReX_REAL.H"
#include "ERF_ProbCommon.H"
#include "Prob/ERF_CloudChamber.H"
#include "Prob/ERF_HITAnelastic.H"

class Problem : public ProblemBase
{
public:
    Problem (const amrex::Real* problo, const amrex::Real* probhi);

#include "Prob/ERF_InitDensityHSE.H"
#include "Prob/ERF_InitCustomPert.H"
#include "Prob/ERF_InitRayleighDamping.H"
#include "Prob/ERF_UpdateSources.H"

private:
    erf_cloud_chamber::Initialization m_cloud_chamber_config;
    erf_hit_anelastic::Config m_hit_anelastic_config;
    erf_hit_anelastic::RuntimeState m_hit_anelastic_runtime;
};

#endif
