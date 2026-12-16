
    /*
    --------------------------------------------------------
     * RDEL-PRED-BASE-3: base-class for refinement in R^3.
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
     * https://github.com/dengwirda/
     *
    --------------------------------------------------------
     *
     * This class defines the basic "restricted" delaunay
     * predicates for meshing in R^3, as described in:
     *
     * D. Engwirda and D. Ivers, (2016): Off-centre Steiner
     * points for Delaunay-refinement on curved surfaces,
     * Computer-Aided Design, 72, pp. 157-171,
     * http://dx.doi.org/10.1016/j.cad.2015.10.007
     *
     * D. Engwirda, (2016): "Conforming restricted Delaunay
     * mesh generation for piecewise smooth complexes",
     * Procedia Engineering, 163, pp. 84-96,
     * http://dx.doi.org/10.1016/j.proeng.2016.11.024
     *
     * D. Engwirda, (2014): "Locally-optimal Delaunay-
     * refinement and optimisation-based mesh generation",
     * Ph.D. Thesis, School of Mathematics and Statistics,
     * Univ. of Sydney.
     * http://hdl.handle.net/2123/13148
     *
     * building on various previous works on rDT methods,
     * including (primarily):
     *
     * J.D. Boissonnat, S. Oudot, (2005): "Provably Good
     * Sampling and Meshing of Surfaces", Graphical Models,
     * 67, pp. 405-451,
     * https://doi.org/10.1016/j.gmod.2005.01.004
     *
     * C. Jamin, P. Alliez, M. Yvinec, and J.D. Boissonnat,
     * (2015): "CGALmesh: a generic framework for Delaunay
     * mesh generation", ACM Transactions on Mathematical
     * Software (TOMS), 41, pp. 23
     * https://doi.org/10.1145/2699463
     *
     * S.W. Cheng, T.K. Dey, E.A. Ramos, (2010): "Delaunay
     * Refinement for Piecewise Smooth Complexes",
     * Discrete & Computational Geometry, 43, pp. 121-166,
     * https://doi.org/10.1007/s00454-008-9109-3
     *
     * The use of dual "faces" to identify "restricted"
     * edges is an extension of the methods introduced in:
     *
     * L. Rineau, M. Yvinec, (2008): "Meshing 3D Domains
     * Bounded by Piecewise Smooth Surfaces", Proc. of the
     * 16th International Meshing Roundtable, pp. 443-460,
     * https://doi.org/10.1007/978-3-540-75103-8_25
     *
     * Testing "restricted-ness" by incrementally clipping
     * against dual half-planes is an elaboration on ideas
     * introduced in:
     *
     * B. Levy, (2016): "Robustness and efficiency of
     * geometric programs: The Predicate Construction Kit
     * (PCK)", 72, pp. 3-12,
     * https://doi.org/10.1016/j.cad.2015.10.004
     *
     * though I make use of an "epsilon"-based strategy
     * designed to support geometry predicates that return
     * intersections that may be "imprecise".
     *
    --------------------------------------------------------
     */

#   pragma once

#   ifndef __RDEL_PRED_BASE_3__
#   define __RDEL_PRED_BASE_3__

    namespace mesh {

    template <
    typename G ,
    typename M
             >
    class rdel_pred_base_3
    {
    public  :

    /*------------ base-class for refinement kern. in R^3 */

    typedef G                           geom_type ;
    typedef M                           mesh_type ;

    typedef typename
            mesh_type::real_type        real_type ;
    typedef typename
            mesh_type::iptr_type        iptr_type ;

    typedef containers::
            fixed_array<iptr_type, 2>   half_type ;

    typedef typename
            geom_type::line_type        line_type ;
    typedef typename
            geom_type::flat_type        flat_type ;
    typedef typename
            geom_type::disc_type        disc_type ;
    typedef typename
            geom_type::ball_type        ball_type ;

    /*
    --------------------------------------------------------
     * CLIP-DUAL: test pt. wrt dual halfplanes.
    --------------------------------------------------------
     */

    template <
        typename  half_list
             >
    __static_call
    __normal_call bool_type clip_dual (
        mesh_type &_mesh,  // mesh object
        half_list &_hset,  // list of halfspace objects
        real_type *_ppos,  // point to test
        bool_type &_safe,
        real_type  _rtol
        )
    {
    /*-------- test PPOS against adjacent dual halfplanes */
        double _PPOS[3] ;
        _PPOS[0] =  _ppos[0] ;
        _PPOS[1] =  _ppos[1] ;
        _PPOS[2] =  _ppos[2] ;

        _safe = true ;

        for(auto _hpos = _hset.count() ;
                 _hpos-- != +0 ; )
        {
            auto _anod = _hset[_hpos][0] ;
            auto _bnod = _hset[_hpos][1] ;

            double _APOS[4] ;
            _APOS[0] = _mesh.
            _tria.node(_anod)->pval(0) ;
            _APOS[1] = _mesh.
            _tria.node(_anod)->pval(1) ;
            _APOS[2] = _mesh.
            _tria.node(_anod)->pval(2) ;
            _APOS[3] = _mesh.
            _tria.node(_anod)->pval(3) ;

            double _BPOS[4] ;
            _BPOS[0] = _mesh.
            _tria.node(_bnod)->pval(0) ;
            _BPOS[1] = _mesh.
            _tria.node(_bnod)->pval(1) ;
            _BPOS[2] = _mesh.
            _tria.node(_bnod)->pval(2) ;
            _BPOS[3] = _mesh.
            _tria.node(_bnod)->pval(3) ;

            double _sign = +0.0;
            if (_bnod > _anod)
            _sign = +geompred::bisect3w (
                (double*) _APOS,
                (double*) _BPOS,
                (double*) _PPOS) ;
            else
            _sign = -geompred::bisect3w (
                (double*) _BPOS,
                (double*) _APOS,
                (double*) _PPOS) ;

    /*-------- "fatten" dual cavity to filter imprecision */
            if (_sign >= -_rtol &&
                _sign <= +_rtol)
                _safe  =  false;

            if (_sign <  -_rtol) return false ;
        }

        return true ;
    }

    /*
    --------------------------------------------------------
     * EDGE-LOOP: assemble tria.'s adj. to edge.
    --------------------------------------------------------
     */

    template <
    typename      list_type
             >
    __static_call
    __normal_call void_type edge_loop (
        mesh_type &_mesh,  // mesh object
        iptr_type *_enod,  // array of edge node indexing
        iptr_type  _tadj,  // index of adj. simplex
        iptr_type  _fadj,  // index of face in adj. cell
        list_type &_loop   // list of cells adj. to edge
        )
    {
    /*----------------- assemble edge-adj. cells in-order */
        iptr_type _tcur = _tadj ;
        iptr_type _fcur = _fadj ;

        iptr_type _null =
            _mesh._tria.null_flag ();

        while (true)
        {
            _loop.push_tail ( _tcur);

            iptr_type _tpos = _tcur ;
            iptr_type _fpos ;
            iptr_type _tmrk ;
            for(_fpos = +4; _fpos-- != +0; )
            {
                if(_fpos == _fcur) continue;

                iptr_type _fnod[  +4] ;
                mesh_type::tria_type::
                    tria_type::
                face_node(_fnod, _fpos, 3, 2);
                _fnod[ +0] = _mesh._tria.
                 tria(_tpos)->node(_fnod[ 0]);
                _fnod[ +1] = _mesh._tria.
                 tria(_tpos)->node(_fnod[ 1]);
                _fnod[ +2] = _mesh._tria.
                 tria(_tpos)->node(_fnod[ 2]);

                iptr_type _same = +0;
                if (_fnod[0] == _enod[0] ||
                    _fnod[0] == _enod[1] )
                    _same += +1 ;
                if (_fnod[1] == _enod[0] ||
                    _fnod[1] == _enod[1] )
                    _same += +1 ;
                if (_fnod[2] == _enod[0] ||
                    _fnod[2] == _enod[1] )
                    _same += +1 ;

                if (_same == +2) { break ; }
            }

            _mesh._tria.find_pair(
            _tpos, _tcur,
            _fpos, _fcur, _tmrk) ;

            if (_tcur == _tadj)  { break ; }
            if (_tcur == _null)  { break ; }
        }
    }

    /*
    --------------------------------------------------------
     * TEST-SPAN: return kind of span for [a,b].
    --------------------------------------------------------
     */

    enum span_kind :    unsigned char { 
        unchecked_edge, 
         internal_edge,
         external_edge, 
        supported_edge} ;

    real_type  static constexpr _beta = +1.05 ;

    __static_call
    __normal_call span_kind test_span (
        mesh_type &_mesh,
         typename 
        mesh_type ::face_list & _face ,
        iptr_type  _tpos, 
        iptr_type  _anod, 
        iptr_type  _bnod,
        bool_type  _need, 
        real_type  _rsqr
        )
    {
        span_kind _kind = internal_edge ;
        iptr_type _cell = _tpos ;
        iptr_type _head = -1 ;
        do
        {
            auto _tet = _mesh._tria.tria(_cell) ;
            iptr_type _sub[4], _exit ;
            for (_exit = 0; _exit < 4; ++_exit)
            {
                if (_exit == _head) continue ;

                mesh_type::tria_type::tria_type::
                face_node(_sub, _exit, 3, 2) ;

                auto _opp  = _tet->node(_sub[3]);
                if ( _opp != _anod && 
                     _opp != _bnod) break;
            }
            if (_exit == 4) return _kind ;

            iptr_type _kpos = 0 ;
            while (_tet->node(_sub[_kpos]) == _anod ||
                   _tet->node(_sub[_kpos]) == _bnod)
                _kpos += 1;

            auto _cnod = _tet->node(_sub[_kpos]) ;

            typename mesh_type::face_data _key;
            _key._node[0] = _anod ;
            _key._node[1] = _bnod ;
            _key._node[2] = _cnod ;

            auto _hptr = &_key._node[0] + 0 ;
            auto _tptr = &_key._node[0] + 3 ;
            algorithms::isort(
                _hptr, _tptr, std::less<iptr_type>());

            typename mesh_type::face_list::
                     item_type *_ptr = nullptr;
            if(!_face.find(_key, _ptr) && 
                    &_face != &_mesh._fset)
                _mesh._fset.find (_key, _ptr) ;

            if (_ptr && 
                _ptr->_data._kind != mesh::null_item)
            {
            if (!_need) return external_edge;

            _kind = external_edge ;
            if (_ptr->_data._kind == mesh::good_item)
            {
                real_type _ball[4] ;
                geometry::perp_ball_3d(_ball,
                   &_mesh._tria.
                     node(_anod)->pval(0),
                   &_mesh._tria.
                     node(_bnod)->pval(0),
                   &_mesh._tria.
                     node(_cnod)->pval(0)
                    )  ;
                if (_rsqr < _beta * _beta * _ball[3])
                    return supported_edge ;
            }
            }

            iptr_type  _next, _mark;
            _mesh._tria.find_pair(
                _cell, _next, _exit, _head, _mark) ;

            _cell = _next ;
        }
        while (_cell != _tpos && 
               _cell != _mesh._tria.null_flag()) ;

        return _kind  ;
    }

    /*
    --------------------------------------------------------
     * THIN-TRIA: TRUE if trapped in a thin gap. 
    --------------------------------------------------------
     */

    __static_call
    __normal_call bool_type thin_tria (
        mesh_type &_mesh,
         typename 
        mesh_type ::face_list & _face ,
         typename 
        mesh_type ::star_node & _star ,
        iptr_type  _tpos, 
        iptr_type *_tnod,
        iptr_type  _nbnd, 
        real_type *_llen,
        real_type  _lmin, 
        real_type  _rsqr,
        real_type  _dlim, 
        real_type  _bal2
        )
    {
        bool_type _full = _nbnd != 0;
        bool_type _need = !_full && _rsqr >= _dlim ;

        span_kind _cache[4][4] = {} ;
        auto edge = [&](iptr_type _i, iptr_type _j)
        {
            if (_j < _i) std::swap(_i, _j) ;
            auto &_kind = _cache[_i][_j] ;
            if (_kind == unchecked_edge)
            {
                _kind = test_span(
                    _mesh, _face, _tpos,
                _tnod[_i], _tnod[_j], _need, _rsqr) ;
            }
            return _kind ;
        } ;

    //  test min edges until one links across a gap
        auto link = [&]() -> bool_type
        {
            for(auto _epos = 0; _epos < 6; ++_epos)
            {
                if (_llen[_epos] != _lmin) continue ;

                iptr_type _ij[4] ;
                mesh_type::tria_type::tria_type::
                    face_node(_ij, _epos, 3, 1);

                auto _i = _ij[0] ;
                auto _j = _ij[1] ;
                iptr_type _fd[2] = {
               _star.fdim(_mesh._tria, _tnod[_i]) ,
               _star.fdim(_mesh._tria, _tnod[_j])
                    } ;
                bool_type _span = _fd[0] < +2 &&
                                  _fd[1] < +2  ;

                if (_span || 
                     edge(_i, _j) == internal_edge)
                    return true ;
            }
            return false ;
        } ;

    //  3+1 case: cell adj. to >= 1 restricted face
        if (_full)
        {
            real_type  _rlim = std:: max(
                _dlim, _beta * _beta * _bal2) ;

            return _rsqr < _rlim && link() ;
        }

    //  2+2 case: two opposite edges on the surface
        if (!link()) return false ;
        auto join = [&](iptr_type _i, iptr_type _j)
        {
            auto _s = edge(_i, _j);
            return _need ? _s == supported_edge
                         : _s !=  internal_edge  ;
        } ;

        return ( (join(+0, +1) && join(+2, +3)) ||
                 (join(+0, +2) && join(+1, +3)) ||
                 (join(+0, +3) && join(+1, +2)) );
    }

    /*
    --------------------------------------------------------
     * EDGE-BALL: calc. edge-based circumballs.
    --------------------------------------------------------
     */

    __static_call
    __normal_call bool_type edge_ball (
        geom_type &_geom,  // geometry object
        mesh_type &_mesh,  // mesh object
        iptr_type  _tadj,  // index of adj. simplex
        iptr_type  _eadj,  // index of edge in adj. cell
        real_type *_ebal,  // circumball on edge
        real_type *_sbal,  // circumball on geometry
        char_type &_feat,  // returned feature kind
        char_type *_topo,  // returned topology tag
        iptr_type &_part   // returned geometry tag
        )
    {
        real_type static const _rEPS =
            std::pow(std::numeric_limits
                <real_type>::epsilon(),+.85);

    /*--------------------------- assemble local indexing */
        iptr_type _enod[ +4] ;
        mesh_type::tria_type::tria_type::
        face_node(_enod, _eadj, 3, 1);
        _enod[0] =_mesh._tria.
         tria(_tadj)->node(_enod[ 0]);
        _enod[1] =_mesh._tria.
         tria(_tadj)->node(_enod[ 1]);

        if (_enod[1] < _enod[0])
            std::swap( _enod[0],_enod[1]);

    /*--------------------------- init. output balls = 0. */
        _ebal[0] = (real_type) +0. ;
        _ebal[1] = (real_type) +0. ;
        _ebal[2] = (real_type) +0. ;
        _ebal[3] = (real_type) +0. ;

        _sbal[0] = (real_type) +0. ;
        _sbal[1] = (real_type) +0. ;
        _sbal[2] = (real_type) +0. ;
        _sbal[3] = (real_type) +0. ;

    /*--------------------------- get local neighbourhood */
        iptr_type _fadj;
        for (_fadj = +4; _fadj-- != +0; )
        {
            iptr_type _fnod[ +4] ;
            mesh_type::tria_type::
                tria_type::
            face_node(_fnod, _fadj, 3, 2);
            _fnod[0] =_mesh._tria.
             tria(_tadj)->node(_fnod[ 0]);
            _fnod[1] =_mesh._tria.
             tria(_tadj)->node(_fnod[ 1]);
            _fnod[2] =_mesh._tria.
             tria(_tadj)->node(_fnod[ 2]);

            iptr_type _same = +0;
            if (_fnod[0] == _enod[0] ||
                _fnod[0] == _enod[1] )
                _same += +1 ;
            if (_fnod[1] == _enod[0] ||
                _fnod[1] == _enod[1] )
                _same += +1 ;
            if (_fnod[2] == _enod[0] ||
                _fnod[2] == _enod[1] )
                _same += +1 ;

            if (_same == +2) { break ; }
        }

        containers::array<iptr_type> _tset ;
        containers::array<half_type> _hset ;
        _tset. set_alloc(+32);
        _hset. set_alloc(+32);
         edge_loop (
            _mesh, _enod, _tadj, _fadj, _tset) ;

        if (_tset.count()<+3) return false ;

    /*--------------------------- get the face circumball */
        flat_type _flat;
        geometry::
            perp_ball_3d( _ebal ,
           &_mesh._tria.
        node(_enod[0])->pval(0) ,
           &_mesh._tria.
        node(_enod[1])->pval(0) ) ;

        real_type _evec[ 3] = {
            _mesh._tria.
        node(_enod[1])->pval(0) -
            _mesh._tria.
        node(_enod[0])->pval(0) ,
            _mesh._tria.
        node(_enod[1])->pval(1) -
            _mesh._tria.
        node(_enod[0])->pval(1) ,
            _mesh._tria.
        node(_enod[1])->pval(2) -
            _mesh._tria.
        node(_enod[0])->pval(2) } ;

    /*--------------------------- calc. intersection halo */
        _flat._bnds.set_alloc (_tset.count ()) ;

        for (auto _tpos  = _tset.head();
                  _tpos != _tset.tend();
                ++_tpos  )
        {
            _flat._bnds.push_tail(
           &_mesh._tria.tria(*_tpos)->circ(0)) ;
        }

    /*--------------------------- find loc. intersections */
        _flat._ppos[0] = _ebal[0] ;
        _flat._ppos[1] = _ebal[1] ;
        _flat._ppos[2] = _ebal[2] ;

        _flat._nvec[0] = _evec[0] ;
        _flat._nvec[1] = _evec[1] ;
        _flat._nvec[2] = _evec[2] ;

        mesh::keep_all_3d <
            real_type ,
            iptr_type     > _pred ;

        if(!_geom.intersect(_flat, _pred) )
    /*--------------------------- face cant be restricted */
            return false  ;

    /*--------------------------- form list of halfplanes */
        for (auto _tpos  = _tset.head();
                  _tpos != _tset.tend();
                ++_tpos  )
        {
        for (auto _enum = +6; _enum-- != +0; )
        {
            iptr_type _ENOD[ +4] ;
            mesh_type::tria_type::
                tria_type::
            face_node(_ENOD, _enum, 3, 1);
            _ENOD[ +0] = _mesh._tria.
                tria(*_tpos)->node(_ENOD[0]) ;
            _ENOD[ +1] = _mesh._tria.
                tria(*_tpos)->node(_ENOD[1]) ;

            iptr_type _iend = +0;
            iptr_type _jend = +0;
            if (_ENOD[0] == _enod[0] ||
                _ENOD[0] == _enod[1] )
                _iend += +1 ;
            if (_ENOD[1] == _enod[0] ||
                _ENOD[1] == _enod[1] )
                _jend += +1 ;

            if (_iend+_jend != +1 ) continue ;

            half_type _hdat ;
            if (_iend == +1 )
            {
                _hdat[0] =  _ENOD[1] ;
                _hdat[1] =  _ENOD[0] ;
                _hset.push_tail(_hdat) ;
            }
            if (_jend == +1 )
            {
                _hdat[0] =  _ENOD[0] ;
                _hdat[1] =  _ENOD[1] ;
                _hset.push_tail(_hdat) ;
            }
        }
        }

    /*--------------------------- size loc. neighbourhood */
        real_type _radj  = (real_type)+.0 ;
        real_type _lmin = 
                 geometry::lensqr_3d (
           &_mesh._tria.node(
                _enod[0])->pval(0),
           &_mesh._tria.node(
                _enod[1])->pval(0)) ;

        for (auto _tpos  = _tset.head();
                  _tpos != _tset.tend();
                ++_tpos  )
        {
        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(*_tpos)->circ(0),
           &_mesh._tria.node(
            _mesh._tria.tria(
           *_tpos)->node(0))->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(*_tpos)->circ(0),
           &_mesh._tria.node(
            _mesh._tria.tria(
           *_tpos)->node(1))->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(*_tpos)->circ(0),
           &_mesh._tria.node(
            _mesh._tria.tria(
           *_tpos)->node(2))->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(*_tpos)->circ(0),
           &_mesh._tria.node(
            _mesh._tria.tria(
           *_tpos)->node(3))->pval(0)) ;
        }

        _radj /= (+4. * _tset.count()) ;

    /*--------------------------- test loc. intersections */
        auto _iful = _pred._list.tend() ;
        auto _imax = _pred._list.tend() ;

        real_type _RTOL  = 
            _rEPS * std::min(_radj, _lmin) ;

        real_type _dmax  =
       -std::numeric_limits<real_type>::infinity() ;
        real_type _dful  =
       -std::numeric_limits<real_type>::infinity() ;

        bool_type _safe  ;
        for (auto _iter  = _pred._list.head() ;
                  _iter != _pred._list.tend() ;
                ++_iter  )
        {
            if (clip_dual( _mesh, _hset,
                 &_iter->pval(0), _safe, _RTOL) )
            {
    /*--------------------------- prune near-degeneracies */
                if(!_safe)
                {
                real_type _PPOS[4];
                _PPOS[0] = _iter->pval(0) ;
                _PPOS[1] = _iter->pval(1) ;
                _PPOS[2] = _iter->pval(2) ;
                _PPOS[3] = (real_type)+0. ; // weight = 0

                typename mesh_type::
                         tria_type::
                         tria_pred::
                template circ_pred<
                typename mesh_type::tria_type>
                    _isDT (&_PPOS[ +0]) ;

                bool_type _okay = false ;
                for (auto _tpos =_tset.head();
                !_okay && _tpos!=_tset.tend();
                        ++_tpos )
                {
                    _okay = _okay ||
                _isDT(_mesh._tria, *_tpos, 0);
                }

                if(!_okay)     continue ;
                }

    /*--------------------------- dist to face circumball */
                real_type _dsqr =
                geometry::lensqr_3d(
                    _ebal,
                   &_iter->pval( 0)) ;

    /*--------------------------- keep furthest from ball */
                if (_dsqr > _dmax )
                {
                    _dmax = _dsqr ;
                    _imax = _iter ;
                }

                if (_dsqr > _dful &&
                    _safe )
                {
                    _dful = _dsqr ;
                    _iful = _iter ;
                }
            }
        }

        if(_iful != _pred._list.tend() )
        {
    /*--------------------------- keep best intersections */
        _sbal[ 0] = _iful->pval(0);
        _sbal[ 1] = _iful->pval(1);
        _sbal[ 2] = _iful->pval(2);

        _part     = _iful->itag ();
        _feat     = _iful->feat ();

        _topo[ 0] = _iful->topo(0);
        _topo[ 1] = _iful->topo(1);

    /*--------------------------- eval. surf. ball radius */
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_enod[0])->pval(0)) ;
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_enod[1])->pval(0)) ;

        _sbal[ 3]/= (real_type) +2.;

    /*--------------------------- return restricted state */
        return (  true ) ;
        }
        else
        if(_imax != _pred._list.tend() )
        {
    /*--------------------------- keep best intersections */
        _sbal[ 0] = _imax->pval(0);
        _sbal[ 1] = _imax->pval(1);
        _sbal[ 2] = _imax->pval(2);

        _part     = _imax->itag ();
        _feat     = _imax->feat ();

        _topo[ 0] = _imax->topo(0);
        _topo[ 1] = _imax->topo(1);

    /*--------------------------- eval. surf. ball radius */
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_enod[0])->pval(0)) ;
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_enod[1])->pval(0)) ;

        _sbal[ 3]/= (real_type) +2.;

    /*--------------------------- return restricted state */
        return (  true ) ;
        }

        return ( false ) ;
    }

    /*
    --------------------------------------------------------
     * FACE-BALL: calc. face-based circumballs.
    --------------------------------------------------------
     */

    __static_call
    __normal_call bool_type face_ball (
        geom_type &_geom,  // geometry object
        mesh_type &_mesh,  // mesh object
        iptr_type  _tadj,  // index of adj. simplex
        iptr_type  _fadj,  // index of face in adj. cell
        real_type *_fbal,  // circumball on edge
        real_type *_sbal,  // circumball on geometry
        char_type &_feat,  // returned feature kind
        char_type *_topo,  // returned topology tag
        iptr_type &_part   // returned geometry tag
        )
    {
        real_type static const _rEPS =
            std::pow(std::numeric_limits
                <real_type>::epsilon(),+.85);

    /*--------------------------- init. output balls = 0. */
        _fbal[0] = (real_type) +0. ;
        _fbal[1] = (real_type) +0. ;
        _fbal[2] = (real_type) +0. ;
        _fbal[3] = (real_type) +0. ;

        _sbal[0] = (real_type) +0. ;
        _sbal[1] = (real_type) +0. ;
        _sbal[2] = (real_type) +0. ;
        _sbal[3] = (real_type) +0. ;

    /*--------------------------- get local neighbourhood */
        iptr_type _topp = +0 ;
        iptr_type _fopp = +0 ;
        iptr_type _tmrk = +0 ;
        _mesh. _tria.find_pair (
        _tadj, _topp,
        _fadj, _fopp, _tmrk) ;

    /*--------------------------- skip faces adj. to hull */
        if (_topp == _mesh._tria.null_flag())
            return ( false ) ;

    /*--------------------------- assemble local indexing */
        if (_topp < _tadj)
        {
            std::swap(_tadj, _topp);
            std::swap(_fadj, _fopp);
        }

        iptr_type _fnod[ +4] ;
        mesh_type::tria_type::tria_type::
        face_node(_fnod, _fadj, 3, 2);
        _fnod[0] =_mesh._tria.
         tria(_tadj)->node(_fnod[ 0]);
        _fnod[1] =_mesh._tria.
         tria(_tadj)->node(_fnod[ 1]);
        _fnod[2] =_mesh._tria.
         tria(_tadj)->node(_fnod[ 2]);
        _fnod[3] =_mesh._tria.
         tria(_tadj)->node(_fnod[ 3]);

        iptr_type _onod[ +4] ;
        mesh_type::tria_type::tria_type::
        face_node(_onod, _fopp, 3, 2);
        _onod[0] =_mesh._tria.
         tria(_topp)->node(_onod[ 0]);
        _onod[1] =_mesh._tria.
         tria(_topp)->node(_onod[ 1]);
        _onod[2] =_mesh._tria.
         tria(_topp)->node(_onod[ 2]);
        _onod[3] =_mesh._tria.
         tria(_topp)->node(_onod[ 3]);

    /*--------------------------- calc. faceted face-ball */
        iptr_type  _FNOD[ 3] ;
        _FNOD[0] = _fnod[ 0] ;
        _FNOD[1] = _fnod[ 1] ;
        _FNOD[2] = _fnod[ 2] ;

        algorithms::isort(
            &_FNOD[0], &_FNOD[3] ,
                std::less<iptr_type>()) ;

        geometry::perp_ball_3d( _fbal ,
           &_mesh._tria.
             node(_FNOD[0])->pval(0),
           &_mesh._tria.
             node(_FNOD[1])->pval(0),
           &_mesh._tria.
             node(_FNOD[2])->pval(0)) ;

        real_type _nvec[3];
        geometry::tria_norm_3d(
           &_mesh._tria.
             node(_FNOD[0])->pval(0),
           &_mesh._tria.
             node(_FNOD[1])->pval(0),
           &_mesh._tria.
             node(_FNOD[2])->pval(0),
            _nvec) ;

    /*--------------------------- est. dual voronoi patch */
        real_type  _ival, _jval;
        geometry::proj_line_3d(
           &_mesh._tria.tria(_tadj)->circ(0),
            _fbal, _nvec, _ival) ;

        geometry::proj_line_3d(
           &_mesh._tria.tria(_topp)->circ(0),
            _fbal, _nvec, _jval) ;

        real_type _diff ;
        _diff =   _jval - _ival;

        _ival -=  _diff * _rEPS;

        line_type _line;
        _line._ipos[0] =
        _fbal[0] + _ival*_nvec [0] ;
        _line._ipos[1] =
        _fbal[1] + _ival*_nvec [1] ;
        _line._ipos[2] =
        _fbal[2] + _ival*_nvec [2] ;

        _jval +=  _diff * _rEPS;

        _line._jpos[0] =
        _fbal[0] + _jval*_nvec [0] ;
        _line._jpos[1] =
        _fbal[1] + _jval*_nvec [1] ;
        _line._jpos[2] =
        _fbal[2] + _jval*_nvec [2] ;

    /*--------------------------- calc. intersection halo */
        mesh::keep_all_3d <
            real_type ,
            iptr_type     > _pred;

        if(!_geom.intersect(_line, _pred) )
    /*--------------------------- face cant be restricted */
            return false  ;

    /*--------------------------- size loc. neighbourhood */
        real_type _radj = (real_type)+.0 ;

        auto _ipos = &_mesh.
            _tria.node(_fnod[0])->pval(0);
        auto _jpos = &_mesh.
            _tria.node(_fnod[1])->pval(0);
        auto _kpos = &_mesh.
            _tria.node(_fnod[2])->pval(0);

        real_type _lmin = std::min({
        geometry::lensqr_3d(_ipos, _jpos),
        geometry::lensqr_3d(_jpos, _kpos),
        geometry::lensqr_3d(_kpos, _ipos)
            } ) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(_tadj)->circ(0),
           &_mesh._tria.node(
                _fnod[0])->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(_tadj)->circ(0),
           &_mesh._tria.node(
                _fnod[1])->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(_tadj)->circ(0),
           &_mesh._tria.node(
                _fnod[2])->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(_tadj)->circ(0),
           &_mesh._tria.node(
                _fnod[3])->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(_topp)->circ(0),
           &_mesh._tria.node(
                _onod[0])->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(_topp)->circ(0),
           &_mesh._tria.node(
                _onod[1])->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(_topp)->circ(0),
           &_mesh._tria.node(
                _onod[2])->pval(0)) ;

        _radj += geometry::lensqr_3d (
           &_mesh._tria.tria(_topp)->circ(0),
           &_mesh._tria.node(
                _onod[3])->pval(0)) ;

        _radj /=     (real_type)+8. ;

    /*--------------------------- form list of halfplanes */
        containers::
        fixed_array<half_type, 6> _hset ;

        _hset[0][0] = _fnod[3] ;
        _hset[0][1] = _fnod[0] ;
        _hset[1][0] = _fnod[3] ;
        _hset[1][1] = _fnod[1] ;
        _hset[2][0] = _fnod[3] ;
        _hset[2][1] = _fnod[2] ;

        _hset[3][0] = _onod[3] ;
        _hset[3][1] = _fnod[0] ;
        _hset[4][0] = _onod[3] ;
        _hset[4][1] = _fnod[1] ;
        _hset[5][0] = _onod[3] ;
        _hset[5][1] = _fnod[2] ;

    /*--------------------------- test loc. intersections */
        auto _iful = _pred._list.tend() ;
        auto _imax = _pred._list.tend() ;

        real_type _RTOL  = 
            _rEPS * std::min(_radj, _lmin) ;

        real_type _dmax  =
       -std::numeric_limits<real_type>::infinity() ;
        real_type _dful  =
       -std::numeric_limits<real_type>::infinity() ;

        bool_type _safe  ;
        for (auto _iter  = _pred._list.head() ;
                  _iter != _pred._list.tend() ;
                ++_iter  )
        {
            if (clip_dual( _mesh, _hset,
                 &_iter->pval(0), _safe, _RTOL) )
            {
    /*--------------------------- prune near-degeneracies */
                if(!_safe)
                {
                real_type _PPOS[4];
                _PPOS[0] = _iter->pval(0) ;
                _PPOS[1] = _iter->pval(1) ;
                _PPOS[2] = _iter->pval(2) ;
                _PPOS[3] = (real_type)+0. ; // weight = 0

                typename mesh_type::
                         tria_type::
                         tria_pred::
                template circ_pred<
                typename mesh_type::tria_type>
                    _isDT (&_PPOS[ +0]) ;

                bool_type _okay =
                _isDT(_mesh._tria, _tadj, 0)||
                _isDT(_mesh._tria, _topp, 0) ;

                if (!_okay) continue ;
                }

    /*--------------------------- dist to face circumball */
                real_type _dsqr =
                geometry::lensqr_3d(
                    _fbal,
                   &_iter->pval( 0)) ;

    /*--------------------------- keep furthest from ball */
                if (_dsqr > _dmax )
                {
                    _dmax = _dsqr ;
                    _imax = _iter ;
                }

                if (_dsqr > _dful &&
                    _safe )
                {
                    _dful = _dsqr ;
                    _iful = _iter ;
                }
            }
        }

        if(_iful != _pred._list.tend() )
        {
    /*--------------------------- keep best intersections */
        _sbal[ 0] = _iful->pval(0);
        _sbal[ 1] = _iful->pval(1);
        _sbal[ 2] = _iful->pval(2);

        _part     = _iful->itag ();
        _feat     = _iful->feat ();

        _topo[ 0] = _iful->topo(0);
        _topo[ 1] = _iful->topo(1);

    /*--------------------------- eval. surf. ball radius */
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_fnod[0])->pval(0)) ;
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_fnod[1])->pval(0)) ;
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_fnod[2])->pval(0)) ;

        _sbal[ 3]/= (real_type) +3.;

    /*--------------------------- return restricted state */
        return (  true ) ;
        }
        else
        if(_imax != _pred._list.tend() )
        {
    /*--------------------------- keep best intersections */
        _sbal[ 0] = _imax->pval(0);
        _sbal[ 1] = _imax->pval(1);
        _sbal[ 2] = _imax->pval(2);

        _part     = _imax->itag ();
        _feat     = _imax->feat ();

        _topo[ 0] = _imax->topo(0);
        _topo[ 1] = _imax->topo(1);

    /*--------------------------- eval. surf. ball radius */
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_fnod[0])->pval(0)) ;
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_fnod[1])->pval(0)) ;
        _sbal[ 3]+=
        geometry::lensqr_3d(_sbal ,
       &_mesh._tria.
            node(_fnod[2])->pval(0)) ;

        _sbal[ 3]/= (real_type) +3.;

    /*--------------------------- return restricted state */
        return (  true ) ;
        }

        return ( false ) ;
    }

    /*
    --------------------------------------------------------
     * TRIA-BALL: calc. tria-based circumballs.
    --------------------------------------------------------
     */

    __static_call
    __inline_call bool_type tria_ball (
        geom_type &_geom,  // geometry object
        mesh_type &_mesh,  // mesh object
        iptr_type  _tpos,  // index of adj. simplex
        real_type *_tbal,  // circumball on cell
        iptr_type &_part   // returned geometry tag
        )
    {
    /*--------------------------- assemble local indexing */
        iptr_type  _tnod[4] = {
            _mesh.
        _tria.tria(_tpos)->node(+0) ,
            _mesh.
        _tria.tria(_tpos)->node(+1) ,
            _mesh.
        _tria.tria(_tpos)->node(+2) ,
            _mesh.
        _tria.tria(_tpos)->node(+3)
            } ;

    /*--------------------------- init. local output ball */
        _tbal[0] = _mesh.
            _tria.tria(_tpos)->circ(+0) ;
        _tbal[1] = _mesh.
            _tria.tria(_tpos)->circ(+1) ;
        _tbal[2] = _mesh.
            _tria.tria(_tpos)->circ(+2) ;

        _tbal[3] = (real_type)+.0 ;
        _tbal[3]+=
            geometry::lensqr_3d (_tbal,
               &_mesh._tria.node(
                    _tnod[0])->pval(0)) ;
        _tbal[3]+=
            geometry::lensqr_3d (_tbal,
               &_mesh._tria.node(
                    _tnod[1])->pval(0)) ;
        _tbal[3]+=
            geometry::lensqr_3d (_tbal,
                &_mesh._tria.node(
                    _tnod[2])->pval(0)) ;
        _tbal[3]+=
            geometry::lensqr_3d (_tbal,
               &_mesh._tria.node(
                    _tnod[3])->pval(0)) ;

        _tbal[3]/= (real_type)+4. ;

    /*--------------------------- init. local inpoly ball */

    //  nudge away from orthoball, to sanitise degenerate
    //  cases adj. to sharp boundaries

        real_type constexpr _bump = 0.01 ;

        real_type _test[3] ;
        _test[0] = (real_type)1./4. * (
        _mesh._tria.node(_tnod[0])->pval(0) +
        _mesh._tria.node(_tnod[1])->pval(0) +
        _mesh._tria.node(_tnod[2])->pval(0) +
        _mesh._tria.node(_tnod[3])->pval(0)
            ) ;
        _test[1] = (real_type)1./4. * (
        _mesh._tria.node(_tnod[0])->pval(1) +
        _mesh._tria.node(_tnod[1])->pval(1) +
        _mesh._tria.node(_tnod[2])->pval(1) +
        _mesh._tria.node(_tnod[3])->pval(1)
            ) ;
        _test[2] = (real_type)1./4. * (
        _mesh._tria.node(_tnod[0])->pval(2) +
        _mesh._tria.node(_tnod[1])->pval(2) +
        _mesh._tria.node(_tnod[2])->pval(2) +
        _mesh._tria.node(_tnod[3])->pval(2)
            ) ;

        _test[0] = (1.0 - _bump) * _tbal[0] +
                   (0.0 + _bump) * _test[0] ;
        _test[1] = (1.0 - _bump) * _tbal[1] +
                   (0.0 + _bump) * _test[1] ;
        _test[2] = (1.0 - _bump) * _tbal[2] +
                   (0.0 + _bump) * _test[2] ;

    /*------------------------- evaluate "in--out" status */
        if (_part <= -1 && (_part =
            _geom.is_inside(_test)) < +0)
        {
    /*------------------------- is not a restricted facet */
            return false ;
        }
        else
        {
            return  true ;
        }
    }

    } ;


    }

#   endif   //__RDEL_PRED_BASE_3__



