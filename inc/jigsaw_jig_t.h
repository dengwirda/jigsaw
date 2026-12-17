
    /*
    --------------------------------------------------------
     * JIGSAW's "jig" config. type definition.
    --------------------------------------------------------
     *
     * This program may be freely redistributed under the
     * condition that the copyright notices (including this
     * entire header) are not removed, and no compensation
     * is received through use of the software.  Private,
     * research, and institutional use is free.  You may
     * distribute modified versions of this code UNDER THE
     * CONDITION THAT THIS CODE AND ANY MODIFICATIONS MADE
     * TO IT IN THE SAME FILE REMAIN UNDER COPYRIGHT OF THE
     * ORIGINAL AUTHOR, BOTH SOURCE AND OBJECT CODE ARE
     * MADE FREELY AVAILABLE WITHOUT CHARGE, AND CLEAR
     * NOTICE IS GIVEN OF THE MODIFICATIONS.  Distribution
     * of this code as part of a commercial system is
     * permissible ONLY BY DIRECT ARRANGEMENT WITH THE
     * AUTHOR.  (If you are not directly supplying this
     * code to a customer, and you are instead telling them
     * how they can obtain it for free, then you are not
     * required to make any arrangement with me.)
     *
     * Disclaimer:  Neither I nor THE CONTRIBUTORS warrant
     * this code in any way whatsoever.  This code is
     * provided "as-is" to be used at your own risk.
     *
     * THE CONTRIBUTORS include:
     * (a) The University of Sydney
     * (b) The Massachusetts Institute of Technology
     * (c) Columbia University
     * (d) The National Aeronautics & Space Administration
     * (e) Los Alamos National Laboratory
     *
    --------------------------------------------------------
     *
     * Last updated: 14 Dec., 2026
     *
     * Copyright 2013-2026
     * Darren Engwirda
     * d.engwirda@gmail.com
     * https://github.com/dengwirda
     *
    --------------------------------------------------------
     */

#   pragma once

#   ifndef __JIGSAW_JIG_T__
#   define __JIGSAW_JIG_T__

/*------------------------------------------- "jig" class */

    typedef struct
        {

    /*
    --------------------------------------------------------
     * VERBOSITY - {default=0} verbosity of log-file gene-
     * rated by JIGSAW. Set VERBOSITY > 0 for more output.
    --------------------------------------------------------
     */

        indx_t                  _verbosity ;

    /*
    --------------------------------------------------------
     * NUMTHREAD - {default=0} control for thread-parallel
     * implementations. Set NUMTHREAD <= 0 to autodetect a
     * machine's max-thread allocation.
    --------------------------------------------------------
     */

        indx_t                  _numthread ;

    /*
    --------------------------------------------------------
     * GEOM-SEED - {default = 8} number of "seed" vertices
     * used to initialise mesh generation.
    --------------------------------------------------------
     */

        indx_t                  _geom_seed ;

    /*
    --------------------------------------------------------
     * GEOM_FEAT - {default = false} attempt to auto-detect
     * "sharp-features" in the input geometry. Features can
     * lie adjacent to 1-dim. entities, (i.e. geometry
     * "edges") and/or 2-dim. entities, (i.e. geometry
     * "faces") based on both geometrical and/or topologic-
     * al constraints. Geometrically, features are located
     * between any neighbouring entities that subtend
     * angles less than GEOM_ETAX degrees, where "X" is the
     * (topological) dimension of the feature. Topological-
     * ly, features are located at the apex of any non-man-
     * ifold connections.
    --------------------------------------------------------
     */

        indx_t                  _geom_feat ;

    /*
    --------------------------------------------------------
     * GEOM_ETA1 - {default = 45deg} 1-dim. feature-angle,
     * features are located between any neighbouring
     * "edges" that subtend angles less than ETA1 deg.
    --------------------------------------------------------
     */

        real_t                  _geom_eta1 ;

    /*
    --------------------------------------------------------
     * GEOM_ETA2 - {default = 45deg} 2-dim. feature-angle,
     * features are located between any neighbouring
     * "faces" that subtend angles less than ETA2 deg.
    --------------------------------------------------------
     */

        real_t                  _geom_eta2 ;

    /*
    --------------------------------------------------------
     * GEOM_PHI1 - {default = 60deg} 1-dim. sharp-feature
     * angle, to be "protected" during mesh refinement.
    --------------------------------------------------------
     */

        real_t                  _mesh_phi1 ;

    /*
    --------------------------------------------------------
     * GEOM_PHI2 - {default = 60deg} 2-dim. sharp-feature
     * angle, to be "protected" during mesh refinement.
    --------------------------------------------------------
     */

        real_t                  _mesh_phi2 ;

    /*
    --------------------------------------------------------
     * INIT_NEAR - {default = 1.E-8} relative "zip" tol.
     * applied when processing initial conditions. In cases
     * where "sharp-feature" detection is active, nodes in
     * the initial set are zipped to their nearest feature
     * node if the separation length is less than NEAR*SCAL
     * where SCAL is the max. bounding-box dimension.
    --------------------------------------------------------
     */

        real_t                  _init_near ;

    /*
    --------------------------------------------------------
     * HFUN_SCAL - {default = 'relative'} scaling type for
     * mesh-size function. HFUN_SCAL='relative' interprets
     * mesh-size values as percentages of the (mean) length
     * of the axis-aligned bounding-box (AABB) associated
     * with the geometry. HFUN_SCAL = 'absolute' interprets
     * mesh-size values as absolute measures.
    --------------------------------------------------------
     */

        indx_t                  _hfun_scal ;

    /*
    --------------------------------------------------------
     * HFUN_HMAX - {default = 0.02} max. mesh-size function
     * value. Interpreted based on SCAL setting.
    --------------------------------------------------------
     */

        real_t                  _hfun_hmax ;

    /*
    --------------------------------------------------------
     * HFUN_HMIN - {default = 0.00} min. mesh-size function
     * value. Interpreted based on SCAL setting.
    --------------------------------------------------------
     */

        real_t                  _hfun_hmin ;

    /*
    --------------------------------------------------------
     * BNDS_KERN - {default = 'bnd-tria'} placement of bou-
     * ndary, enforcing conformance w.r.t the triangulation
     * (KERN='bnd-tria') or w.r.t the dual voronoi complex
     * (KERN='bnd-dual').
    --------------------------------------------------------
     */

        indx_t                  _bnds_kern ;

    /*
    --------------------------------------------------------
     * MESH_DIMS - {default=+3} number of "topological" di-
     * mensions to mesh. DIMS=K meshes K-dimensional featu-
     * res, irrespective of the number of spatial dim.'s of
     * the problem (i.e. if the geometry is 3-dimensional
     * and DIMS=2 a surface mesh will be produced).
    --------------------------------------------------------
     */

        indx_t                  _mesh_dims ;

    /*
    --------------------------------------------------------
     * MESH_KERN - {default = 'delfront'} meshing kernel,
     * choice of the standard Delaunay-refinement algorithm
     * (KERN='delaunay') or the Frontal-Delaunay method
     * (KERN='delfront').
    --------------------------------------------------------
     */

        indx_t                  _mesh_kern ;

    /*
    --------------------------------------------------------
     * MESH_ITER - {default = INF} max. number of mesh ref-
     * inement iterations. Set ITER=N to see progress after
     * N iterations.
    --------------------------------------------------------
     */

        indx_t                  _mesh_iter ;

    /*
    --------------------------------------------------------
     * MESH_RULE - bitmask selecting which refinement
     * rules are utilised, with e.g. the status of the bit
     * RULE[MESH_RULE_OFFH] selecting mesh-size adaptive
     * off-centres, see jigsaw_const.h for options.
    --------------------------------------------------------
     */

        indx_t                  _mesh_rule ;

    /*
    --------------------------------------------------------
     * MESH_ORPH - {default=true} allow "orphaned" facets
     * to remain in the mesh. A K-1 dimensional subcell is
     * orphaned if it does not appear in any K-dimensional 
     * cell, e.g. a surface triangle that is not the face 
     * of any interior tetrahedron.
    --------------------------------------------------------
     */

        indx_t                  _mesh_orph ;

    /*
    --------------------------------------------------------
     * MESH_LOCK - {default=false} prevent the refinement
     * of subfaces during subsequent refinement. The
     * refinement of a K-dimensional cell is deferred if
     * doing so would cause any K-1 dimensional subfaces to 
     * be refined.
    --------------------------------------------------------
     */

        indx_t                  _mesh_lock ;

    /*
    --------------------------------------------------------
     * MESH_TOP1 - {default=false} enforce 1-dim. topolog-
     * ical constraints. 1-dim. edges are refined until all
     * embedded nodes are "locally 1-manifold", i.e. nodes
     * are either centred at topological "features", or lie
     * on 1-manifold complexes.
    --------------------------------------------------------
     */

        indx_t                  _mesh_top1 ;

    /*
    --------------------------------------------------------
     * MESH_TOP2 - {default=false} enforce 2-dim. topolog-
     * ical constraints. 2-dim. trias are refined until all
     * embedded nodes are "locally 2-manifold", i.e. nodes
     * are either centred at topological "features", or lie
     * on 2-manifold complexes.
    --------------------------------------------------------
     */

        indx_t                  _mesh_top2 ;

    /*
    --------------------------------------------------------
     * MESH_RAD2 - {default = 1.05} max. radius-edge ratio
     * for 2-tria elements. 2-trias are refined until the
     * ratio of the element circumradii to min. edge length
     * is less-than RAD2.
    --------------------------------------------------------
     */

        real_t                  _mesh_rad2 ;

    /*
    --------------------------------------------------------
     * MESH_RAD3 - {default = 2.05} max. radius-edge ratio
     * for 3-tria elements. 3-trias are refined until the
     * ratio of the element circumradii to min. edge length
     * is less-than RAD3.
    --------------------------------------------------------
     */

        real_t                  _mesh_rad3 ;

    /*
    --------------------------------------------------------
     * MESH_LAM2 - {default = 0.51875} anisotropic radius-
     * diameter ratio for 2-tria elements. Set as zero to
     * disallow anisotropic cells. 
    --------------------------------------------------------
     */

        real_t                  _mesh_lam2 ;

    /*
    --------------------------------------------------------
     * MESH_LAM3 - {default = 0.68750} anisotropic radius-
     * diameter ratio for 3-tria elements. Set as zero to
     * disallow anisotropic cells.
    --------------------------------------------------------
     */

        real_t                  _mesh_lam3 ;

    /*
    --------------------------------------------------------
     * MESH_SIZ1 - {default=4/3+eps} h(x)-based refinement
     * multiplier for 1-dimensional elements. Edges are
     * refined if they are locally larger than SIZ1 * h(x).
    --------------------------------------------------------
     */

        real_t                  _mesh_siz1 ;

    /*
    --------------------------------------------------------
     * MESH_SIZ2 - {default=4/3+eps} h(x)-based refinement
     * multiplier for 2-dimensional elements. Cells are
     * refined if they are locally larger than SIZ2 * h(x).
    --------------------------------------------------------
     */

        real_t                  _mesh_siz2 ;

    /*
    --------------------------------------------------------
     * MESH_SIZ3 - {default=4/3+eps} h(x)-based refinement
     * multiplier for 3-dimensional elements. Cells are
     * refined if they are locally larger than SIZ3 * h(x).
    --------------------------------------------------------
     */

        real_t                  _mesh_siz3 ;

    /*
    --------------------------------------------------------
     * MESH_OFF2 - {default=0.90} radius-edge ratio target
     * for insertion of "shape"-type offcentres for 2-tria
     * elements. When refining an element II, offcentres
     * are positioned to form a new "frontal" element JJ
     * that satisfies JRAD <= OFF2.
    --------------------------------------------------------
     */

        real_t                  _mesh_off2 ;

    /*
    --------------------------------------------------------
     * MESH_OFF3 - {default=1.10} radius-edge ratio target
     * for insertion of "shape"-type offcentres for 3-tria
     * elements. When refining an element II, offcentres
     * are positioned to form a new "frontal" element JJ
     * that satisfies JRAD <= OFF3.
    --------------------------------------------------------
     */

        real_t                  _mesh_off3 ;

    /*
    --------------------------------------------------------
     * MESH_SNK2 - {default=0.20} inflation tolerance for
     * insertion of "sink" offcentres for 2-tria elements.
     * When refining an element II, "sinks" are positioned
     * at the centre of the largest adj. circumball staisf-
     * ying |JBAL-IBAL| < SNK2 * IRAD, where IRAD is the
     * radius of the circumball, and [IBAL,JBAL] are the
     * circumball centres.
    --------------------------------------------------------
     */

        real_t                  _mesh_snk2 ;

    /*
    --------------------------------------------------------
     * MESH_SNK3 - {default=0.33} inflation tolerance for
     * insertion of "sink" offcentres for 3-tria elements.
     * When refining an element II, "sinks" are positioned
     * at the centre of the largest adj. circumball staisf-
     * ying |JBAL-IBAL| < SNK3 * IRAD, where IRAD is the
     * radius of the circumball, and [IBAL,JBAL] are the
     * circumball centres.
    --------------------------------------------------------
     */

        real_t                  _mesh_snk3 ;

    /*
    --------------------------------------------------------
     * MESH_EPS1 - {default=5/12} max. surface-discretisa-
     * tion error multiplier for 1-edge elements. 1-edge
     * elements are refined until the surface-disc. error
     * is less-than EPS1 * HFUN(X).
    --------------------------------------------------------
     */

        real_t                  _mesh_eps1 ;

    /*
    --------------------------------------------------------
     * MESH_EPS2 - {default=5/12} max. surface-discretisa-
     * tion error multiplier for 2-tria elements. 2-tria
     * elements are refined until the surface-disc. error
     * is less-than EPS2 * HFUN(X).
    --------------------------------------------------------
     */

        real_t                  _mesh_eps2 ;

    /*
    --------------------------------------------------------
     * MESH_VOL3 - {default=0.00} min. volume-length ratio
     * for 3-tria elements. 3-tria elements are refined
     * until the volume-length ratio exceeds VOL3. Can be
     * used to supress "sliver" elements.
    --------------------------------------------------------
     */

        real_t                  _mesh_vol3 ;

    /*
    --------------------------------------------------------
     * OPTM_KERN - {default = 'odt+dqdx'} mesh optimisation
     * kernel, choice of an Optimal Delaunay Tessellation
     * strategy (KERN='odt+dqdx') or a Centroidal Voronoi
     * Tessellation method (KERN='cvt+dqdx'). In both cases
     * a hybrid formulation is employed, using a "blend" of
     * ODT/CVT updates, and gradients of a "fall-back" mesh
     * quality function Q.
    --------------------------------------------------------
     */

        indx_t                  _optm_kern ;

    /*
    --------------------------------------------------------
     * OPTM_ITER - {default=16} max. number of mesh optim-
     * isation iterations. Set ITER=N to see progress after
     * N iterations.
    --------------------------------------------------------
     */

        indx_t                  _optm_iter ;

    /*
    --------------------------------------------------------
     * OPTM_COST - {default = 'area-len'} mesh optimisation
     * cost metric, choice of area-length (COST='area-len')
     * or skewed-cosine (COST='skew-cos') functions.
     * The area-length metric is symmetric wrt. both small
     * and large cell angles, and is typically appropriate
     * for simplex-only meshes. The skewed-cosine metric is
     * based on an asymmetric penalisation of large cell
     * angles, and may be useful for staggered primal-dual
     * tessellations.
    --------------------------------------------------------
     */

        indx_t                  _optm_cost ;

    /*
    --------------------------------------------------------
     * OPTM_BETA - {default=0.4950} "momentum"-type weight
     * for gradient descent updates, such that
     * DX' = BETA * DX(K-1) + (1-BETA) * DX(K).
     * Momentum typically improves the convergence of mesh
     * optimisation.
    --------------------------------------------------------
     */

        real_t                  _optm_beta ;

    /*
    --------------------------------------------------------
     * OPTM_ZETA - {default=0.8250} "momentum"-type weight
     * for search direction updates, such that
     * DX* = ZETA * DX' (K) + (1-ZETA) * DX(K).
     * Momentum typically improves the convergence of mesh
     * optimisation.
    --------------------------------------------------------
     */

        real_t                  _optm_zeta ;

    /*
    --------------------------------------------------------
     * OPTM_QTOL - {default=1.E-04} tolerance on mesh cost
     * function for convergence. Iteration on a given node
     * is terminated if adjacent element cost-functions are
     * improved by less than QTOL.
    --------------------------------------------------------
     */

        real_t                  _optm_qtol ;

    /*
    --------------------------------------------------------
     * OPTM_QLIM - {default=.91667} threshold on mesh cost
     * function above which gradient-based optimisation is
     * attempted.
    --------------------------------------------------------
     */

        real_t                  _optm_qlim ;

    /*
    --------------------------------------------------------
     * OPTM_WMIN - {default=-7./8.} lower limit on dual 
     * mesh weights relative to cell radius.
    --------------------------------------------------------
     */

        real_t                  _optm_wmin ;

    /*
    --------------------------------------------------------
     * OPTM_WMAX - {default=+1./80} upper limit on dual 
     * mesh weights relative to cell radius.
    --------------------------------------------------------
     */

        real_t                  _optm_wmax ;

    /*
    --------------------------------------------------------
     * OPTM_TRIA - {default= true} allow for optimisation
     * of TRIA grid geometry.
    --------------------------------------------------------
     */

        indx_t                  _optm_tria ;

    /*
    --------------------------------------------------------
     * OPTM_DUAL - {default=false} allow for optimisation
     * of DUAL grid geometry.
    --------------------------------------------------------
     */

        indx_t                  _optm_dual ;

    /*
    --------------------------------------------------------
     * OPTM_ZIP_ - {default= true} allow for "merge" oper-
     * ations on sub-faces within the optimisation stages.
    --------------------------------------------------------
     */

        indx_t                  _optm_zip_ ;

    /*
    --------------------------------------------------------
     * OPTM_DIV_ - {default= true} allow for "split" oper-
     * ations on sub-faces within the optimisation stages.
    --------------------------------------------------------
     */

        indx_t                  _optm_div_ ;

        } jigsaw_jig_t ;


#   endif   //__JIGSAW_JIG_T__



