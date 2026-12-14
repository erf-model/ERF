#ifndef ERF_COARSE_FINE_Z_FACES_H_
#define ERF_COARSE_FINE_Z_FACES_H_

#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_BoxList.H>

/**
 * The coarse/fine parts of the bottom and top z-faces of a box of a refined level, where (rho w)
 * takes the coarse level's rate of change (erf-model/ERF#5653).
 *
 * A face of the box is coarse/fine where the layer of cells just outside it is not in the level.
 * Where it is -- another box of the level above or below, over all of the face or part of it, as
 * for grids split in z or a level that is not a rectangle -- the face is inside the level, which
 * advances it itself.  The bottom and top of the domain are left out: their (rho w) is set by the
 * boundary conditions.
 *
 * @param[in] ba      BoxArray of the level (cell-centered)
 * @param[in] bx      A box of the level, or a tile of one that spans it in z (cell-centered)
 * @param[in] domain  Domain of the level (cell-centered)
 * @return The coarse/fine faces, as boxes nodal in z, each one face thick
 */
inline amrex::BoxList
CoarseFineZFacesOfBox (const amrex::BoxArray& ba, const amrex::Box& bx, const amrex::Box& domain)
{
    amrex::BoxList faces(amrex::IndexType(amrex::IntVect(0,0,1)));
    for (int side = 0; side < 2; ++side) {
        // The layer of cells just outside this side of the box, and the faces between them
        const int kc = (side == 0) ? bx.smallEnd(2) - 1 : bx.bigEnd(2) + 1;
        const int kf = (side == 0) ? bx.smallEnd(2)     : bx.bigEnd(2) + 1;
        if (kc < domain.smallEnd(2) || kc > domain.bigEnd(2)) { continue; }
        amrex::Box outside(bx);
        outside.setRange(2, kc);
        for (amrex::Box f : ba.complementIn(outside)) {
            f.surroundingNodes(2);
            f.setRange(2, kf);
            faces.push_back(f);
        }
    }
    return faces;
}

#endif
