/* GRTeclyn
 * Copyright 2022 The GRTL collaboration.
 * Please refer to LICENSE in GRTeclyn's root directory.
 */

#include "KerrBHLevel.hpp"

#include "AHFinder.hpp"
#include "AlgebraicConstraintsEnforcer.hpp"
#include "CCZ4RHS.hpp"
#include "Constraints.hpp"
#include "Derivatives.hpp"
#include "FixedGridsTagger.hpp"
#include "GammaCalculator.hpp"
#include "KerrBHInitialData.hpp"
#include "PositiveChiAndLapse.hpp"

#include <cmath>
#include <memory>
#include <string>

BHAmr<KerrBHLevel::num_punctures> *KerrBHLevel::get_bh_amr_ptr()
{
    return dynamic_cast<BHAmr<num_punctures> *>(get_gr_amr_ptr());
}

void KerrBHLevel::variableSetUp()
{
    BL_PROFILE("KerrBHLevel::variableSetUp()");

    // Set up the state variables
    state_variable_set_up();

    Constraints::set_up(state_index);
}

// Things to do during the advance step after RK4 steps
void KerrBHLevel::specific_advance()
{
    amrex::MultiFab &state_new = get_new_data(state_index);
    const auto &state_arrays   = state_new.arrays();

    // The classes to be used
    AlgebraicConstraintsEnforcer algebraic_constraints_enforcer;
    PositiveChiAndLapse positive_chi_lapse;

    // Enforce det(h)=1, the trace free A_ij condition and positive chi and
    // lapse
    amrex::ParallelFor(state_new,
                       [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
                       {
                           algebraic_constraints_enforcer(ix, iy, iz,
                                                          state_arrays[box_no]);
                           positive_chi_lapse(ix, iy, iz, state_arrays[box_no]);
                       });
}

// Initial Data setup for the Kerr Black Hole
void KerrBHLevel::initData()
{
    BL_PROFILE("KerrBHLevel::initData");
    if (get_gr_amr_ptr()->Verbose() > 0)
    {
        amrex::Print() << "KerrBHLevel::initData " << Level() << "\n";
    }

    // Set up the compute class for the KerrBH initial data
    amrex::Real dx = Geom().CellSize(0);
    KerrBHInitialData kerr_initial_data(dx);
    static_assert(std::is_trivially_copyable_v<KerrBHInitialData>,
                  "KerrBHInitialData needs to be device copyable");

    // First set everything to zero (to avoid undefinded values in constraints)
    // then calculate initial data
    amrex::MultiFab &state_new = get_new_data(state_index);
    const auto &state_arrays   = state_new.arrays();
    amrex::ParallelFor(state_new, state_new.nGrowVect(),
                       [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
                       {
                           amrex::CellData<amrex::Real> cell =
                               state_arrays[box_no].cellData(ix, iy, iz);
                           for (int n = 0; n < cell.nComp(); ++n)
                           {
                               cell[n] = 0.;
                           }
                           kerr_initial_data(ix, iy, iz, state_arrays[box_no]);
                       });

    // Gamma^i needs derivatives of the metric, so it is calculated after the
    // initial data has been set everywhere (including the ghost cells)
    if (m_evolution_spatial_derivative_order == 4)
    {
        const GammaCalculator<FourthOrderDerivatives> gamma_calculator(
            Geom().CellSize(0));
        amrex::ParallelFor(
            state_new, [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
            { gamma_calculator(ix, iy, iz, state_arrays[box_no]); });
    }
    else if (m_evolution_spatial_derivative_order == 6)
    {
        const GammaCalculator<SixthOrderDerivatives> gamma_calculator(
            Geom().CellSize(0));
        amrex::ParallelFor(
            state_new, [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
            { gamma_calculator(ix, iy, iz, state_arrays[box_no]); });
    }

    amrex::Gpu::streamSynchronize();

    if (Level() == 0)
    {
        add_ah_finder();
    }
}

// Calculate RHS during RK4 substeps
void KerrBHLevel::specific_eval_rhs(amrex::MultiFab &a_soln,
                                    amrex::MultiFab &a_rhs,
                                    const amrex::Real /*a_time*/)
{
    BL_PROFILE("KerrBHLevel::specific_eval_rhs()");
    const auto &soln_arrays       = a_soln.arrays();
    const auto &const_soln_arrays = a_soln.const_arrays();
    const auto &rhs_arrays        = a_rhs.arrays();
    const auto soln_ghosts        = a_soln.nGrowVect();

    // The classes to be used
    AlgebraicConstraintsEnforcer algebraic_constraints_enforcer;
    PositiveChiAndLapse positive_chi_lapse;

    // Enforce positive chi and lapse, det(h)=1 and trace free A
    amrex::ParallelFor(a_soln, soln_ghosts,
                       [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
                       {
                           algebraic_constraints_enforcer(ix, iy, iz,
                                                          soln_arrays[box_no]);
                           positive_chi_lapse(ix, iy, iz, soln_arrays[box_no]);
                       });

    // Calculate CCZ4 right hand side using dynamic derivative order
    if (m_evolution_spatial_derivative_order == 4)
    {
        CCZ4RHS<FourthOrderDerivatives> ccz4rhs(Geom().CellSize(0));
        MovingPunctureGauge<FourthOrderDerivatives> moving_puncture_gauge(
            Geom().CellSize(0));

        // NB: These are split up to avoid having to pre-compute all the
        //  first and second derivatives in memory on the GPU at once.

        amrex::ParallelFor(
            a_rhs,
            [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
            {
                ccz4rhs.compute_chi_and_h_ij(ix, iy, iz, rhs_arrays[box_no],
                                             const_soln_arrays[box_no]);
            });

        amrex::ParallelFor(
            a_rhs,
            [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
            {
                ccz4rhs.compute_A_ij_and_Theta_and_Gamma(
                    ix, iy, iz, rhs_arrays[box_no], const_soln_arrays[box_no]);
            });

        amrex::ParallelFor(
            a_rhs,
            [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
            {
                moving_puncture_gauge.calculate_rhs(
                    ix, iy, iz, rhs_arrays[box_no], const_soln_arrays[box_no]);

                ccz4rhs.apply_dissipation(ix, iy, iz, rhs_arrays[box_no],
                                          const_soln_arrays[box_no]);
            });
    }
    else if (m_evolution_spatial_derivative_order == 6)
    {
        CCZ4RHS<SixthOrderDerivatives> ccz4rhs(Geom().CellSize(0));
        MovingPunctureGauge<SixthOrderDerivatives> moving_puncture_gauge(
            Geom().CellSize(0));

        // NB: These are split up to avoid having to pre-compute all the
        //  first and second derivatives in memory on the GPU at once.

        amrex::ParallelFor(
            a_rhs,
            [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
            {
                ccz4rhs.compute_chi_and_h_ij(ix, iy, iz, rhs_arrays[box_no],
                                             const_soln_arrays[box_no]);
            });

        amrex::ParallelFor(
            a_rhs,
            [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
            {
                ccz4rhs.compute_A_ij_and_Theta_and_Gamma(
                    ix, iy, iz, rhs_arrays[box_no], const_soln_arrays[box_no]);
            });

        amrex::ParallelFor(
            a_rhs,
            [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
            {
                moving_puncture_gauge.calculate_rhs(
                    ix, iy, iz, rhs_arrays[box_no], const_soln_arrays[box_no]);

                ccz4rhs.apply_dissipation(ix, iy, iz, rhs_arrays[box_no],
                                          const_soln_arrays[box_no]);
            });
    }

    amrex::Gpu::streamSynchronize();
}

// enforce algebraic constraints during RK4 substeps
void KerrBHLevel::specific_update_ode(amrex::MultiFab &a_soln)
{

    AlgebraicConstraintsEnforcer algebraic_constraints_enforcer;
    const auto soln_ghosts = amrex::IntVect(0); // zero ghost cells

    // Enforce the det(h)=1 and trace free A_ij conditions
    const auto &soln_arrays = a_soln.arrays();
    amrex::ParallelFor(
        a_soln, soln_ghosts,
        [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
        { algebraic_constraints_enforcer(ix, iy, iz, soln_arrays[box_no]); });

    amrex::Gpu::streamSynchronize();
}

void KerrBHLevel::tag_cells(amrex::TagBoxArray &a_tag_box_array,
                            amrex::Real /*a_regrid_threshold*/)
{
    BL_PROFILE("KerrBHLevel::tag_cells()");

    const auto &tag_arrays = a_tag_box_array.arrays();

    const FixedGridsTagger tagger(Geom().CellSize(0), Level());

    amrex::ParallelFor(a_tag_box_array,
                       [=] AMREX_GPU_DEVICE(int box_no, int ix, int iy, int iz)
                       { tagger(ix, iy, iz, tag_arrays[box_no]); });
    amrex::Gpu::streamSynchronize();
}

void KerrBHLevel::specific_post_timestep()
{
    BL_PROFILE("KerrBHLevel::specific_post_timestep");

    // Do apparent horizon finding once per coarse timestep, when all levels
    // are at the same time
    if (get_bh_amr_ptr()->ah_finder_enabled() && Level() == 0)
    {
        find_apparent_horizon();
    }
}

void KerrBHLevel::specific_post_init()
{
    BL_PROFILE("KerrBHLevel::specific_post_init()");

    // Find the horizon in the initial data
    if (get_bh_amr_ptr()->ah_finder_enabled() && Level() == 0)
    {
        find_apparent_horizon();
    }
}

void KerrBHLevel::specific_post_restart()
{
    BL_PROFILE("KerrBHLevel::specific_post_restart()");

    // initData is not called on restart so create the finder here. It starts
    // again from the initial guess
    if (Level() == 0)
    {
        add_ah_finder();
    }
}

void KerrBHLevel::specific_post_plotfile(const std::string &a_dir,
                                         std::ostream & /*a_os*/)
{
    if (get_bh_amr_ptr()->ah_finder_enabled() && Level() == 0)
    {
        get_bh_amr_ptr()->get_ah_finder(0).write_plotfile(a_dir);
    }
}

void KerrBHLevel::add_ah_finder()
{
    GRParmParse ah_finder_pp("ah_finder");

    bool ah_finder_enabled{};
    ah_finder_pp.get("enabled", ah_finder_enabled);
    if (!ah_finder_enabled || get_bh_amr_ptr()->ah_finder_enabled())
    {
        return;
    }

    int num_particles{};
    ah_finder_pp.get("num_particles", num_particles);

    KerrBHInitialData::params_t kerr_params;
    kerr_params.fill_params();

    // Default to the horizon radius of the initial data: r_BL = r_+ maps to
    // r = r_+ / 4 in the quasi-isotropic coordinates of KerrBHInitialData
    const amrex::Real mass = kerr_params.mass;
    const amrex::Real spin = kerr_params.spin;
    amrex::Real guess_radius =
        0.25 * (mass + std::sqrt(mass * mass - spin * spin));
    ah_finder_pp.query("guess_radius", guess_radius);
    if (guess_radius <= 0.0)
    {
        ah_finder_pp.error("guess_radius", "must be > 0");
    }

    get_bh_amr_ptr()->add_ah_finder(std::make_unique<AHFinder>(
        num_particles, kerr_params.center, guess_radius, "ah1"));
}

void KerrBHLevel::find_apparent_horizon()
{
    BL_PROFILE("AHFinding");

    const amrex::Real current_time = get_state_data(state_index).curTime();
    const amrex::Real dt           = get_gr_amr_ptr()->dtLevel(Level());
    const amrex::Real restart_time = get_gr_amr_ptr()->get_restart_time();

    get_bh_amr_ptr()->get_ah_finder(0).find(current_time, dt, restart_time);
}
