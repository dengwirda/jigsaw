
    /*
    --------------------------------------------------------
     * FLIP-MESH-2: update mesh topologies.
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
     * Last updated: 30 Nov., 2026
     *
     * Copyright 2013-2026
     * Darren Engwirda
     * d.engwirda@gmail.com
     * https://github.com/dengwirda/
     *
    --------------------------------------------------------
     */

    // from iter_mesh_2.hpp


    /*
    --------------------------------------------------------
     * FLIP-TRI3: assess a face, then select a flip.
    --------------------------------------------------------
     */

    struct flip_data
    {
        iptr_type _itri = -1 ;
        iptr_type _jtri = -1 ;
        iptr_type _node[4] = {} ;
    } ;

    __static_call
    __inline_call bool_type assess_flip_tri3 (
        geom_type &_geom ,
        mesh_type &_mesh ,
        iptr_list &_nmrk ,
        iptr_type  _cell ,
        iptr_type  _edge ,
        conn_list &_conn ,
        conn_filt &_hash ,
        flip_kind  _kind ,
        flip_data &_data
        )
    {
        iptr_type _enod[3] ;
        mesh_type::tri3_type::
            face_node (_enod, _edge, +2, +1) ;
        auto const&_tri3 = _mesh.tri3(_cell) ;
        _enod[0] = _tri3.node(_enod[0]) ;
        _enod[1] = _tri3.node(_enod[1]) ;

        iptr_type _epos = -1 ;
        if(!_mesh.find_edge(_enod, _epos)) 
            return false ;

        _conn.set_count(0) ;
        _mesh.connect_2(_epos, EDGE2_tag, _conn, _hash) ;
        if (_conn.count() != +2 ||
            _conn[0]._kind != TRIA3_tag ||
            _conn[1]._kind != TRIA3_tag ) 
            return false ;

        return assess_flip_t2t2(_geom, _mesh, _nmrk, 
                                _enod, _epos, _conn, 
                                _kind, _data) ;
    }

    __static_call
    __inline_call flip_data select_flip_tri3 (
        geom_type &_geom ,
        mesh_type &_mesh ,
        iptr_list &_nmrk ,
        iptr_type  _cell ,
        iptr_type  _edge ,
        conn_list &_conn ,
        conn_filt &_hash ,
        flip_kind  _kind
        )
    {
        flip_data _data ;
        for (auto _eloc = 0 ; _eloc != +3 ; ++_eloc)
        {
            if(assess_flip_tri3(_geom, _mesh, _nmrk, 
                                _cell, _edge, _conn, 
                                _hash, _kind, _data)) 
                break;
            _edge = (_edge + 2) % 3 ;
        }
        return (  _data ) ;
    }

    /*
    --------------------------------------------------------
     * FLIP-MESH: "flip" mesh topology.
    --------------------------------------------------------
     */

    #include "iter_flip_2.inc"

    __static_call
    __normal_call void_type flip_mesh (
        geom_type &_geom ,  // geometry object
        mesh_type &_mesh ,  // mesh object
        hfun_type &_hfun ,  // spacing object
        iptr_list &_nset ,  // list of nodes active
        mark_list &_mark ,  // sets of node/cell flags
        iptr_type  _imrk ,  // outer iteration marker
        size_t    &_nflp ,  // number of successful flips
        iter_opts &_opts ,  // user options
        iter_stat &_tcpu    // CPU timers/info
        )
    {
    #   ifdef  __use_timers
        typename std ::chrono::
        high_resolution_clock::time_point  _ttic;
        typename std ::chrono::
        high_resolution_clock::time_point  _ttoc;
        typename std ::chrono::
        high_resolution_clock _time ;

        __unreferenced(_time) ; // why does MSVC need this??
    #   endif//__use_timers

    #   define MARKTRI3(_CELL) \
            _mark._tri3[_CELL->_cell]

    #   define MARKQUAD(_CELL) \
            _mark._quad[_CELL->_cell]

        _nflp = (iptr_type) +0 ;

        init_mark(_mesh,
            _mark, std::max(+0 , _imrk - 1) ) ;

    #   ifdef  __use_timers
        _ttic = _time.now() ;
    #   endif//__use_timers

    /*--------------------- init. flip stack as ADJ(NSET) */
        conn_list _flip, _conn ;
        conn_filt _hash ;
        for (auto _iter  = _nset.head();
                  _iter != _nset.tend();
                ++_iter  )
        {
            if (_mesh.node(*_iter).mark() >= 0)
            {
                _conn.set_count(0);
                _mesh.connect_2(
                  &*_iter, POINT_tag, _conn, _hash) ;

                for (auto _cell  = _conn.head();
                          _cell != _conn.tend();
                        ++_cell  )
                {
                if (_cell->_kind == TRIA3_tag)
                {
                if (MARKTRI3( _cell ) != _imrk)
                {
                    MARKTRI3( _cell )  = _imrk ;

                    _flip.push_tail( *_cell) ;
                }
                }
                else
                if (_cell->_kind == QUAD4_tag)
                {
                if (MARKQUAD( _cell ) != _imrk)
                {
                    MARKQUAD( _cell )  = _imrk ;

                    _flip.push_tail( *_cell) ;
                }
                }
                }
            }
        }

    #   ifdef  __use_timers
        _ttoc = _time.now() ;
        _tcpu._init_flip 
                += _tcpu.time_span(_ttic, _ttoc) ;
    #   endif//__use_timers

        flip_core( _geom, _mesh, _hfun, _flip, _mark, 
            _nflp, _opts, _tcpu) ;

    #   undef   MARKQUAD
    #   undef   MARKTRI3
    }

    __static_call
    __normal_call void_type flip_mesh (
        geom_type &_geom ,  // geometry object
        mesh_type &_mesh ,  // mesh object
        hfun_type &_hfun ,  // spacing object
        conn_sets &_CONN ,  // cached node adj. indexing
        iptr_list &_nset ,  // list of nodes active
        mark_list &_mark ,  // sets of node/cell flags
        iptr_type  _imrk ,  // outer iteration marker
        size_t    &_nflp ,  // number of successful flips
        iter_opts &_opts ,  // user options
        iter_stat &_tcpu    // CPU timers/info
        )
    {
    #   ifdef  __use_timers
        typename std ::chrono::
        high_resolution_clock::time_point  _ttic;
        typename std ::chrono::
        high_resolution_clock::time_point  _ttoc;
        typename std ::chrono::
        high_resolution_clock _time ;

        __unreferenced(_time) ; // why does MSVC need this??
    #   endif//__use_timers

    #   define MARKTRI3(_CELL) \
            _mark._tri3[_CELL->_cell]

    #   define MARKQUAD(_CELL) \
            _mark._quad[_CELL->_cell]

        _nflp = (iptr_type) +0 ;

        init_mark(_mesh,
            _mark, std::max(+0 , _imrk - 1) ) ;

    #   ifdef  __use_timers
        _ttic = _time.now() ;
    #   endif//__use_timers

    /*--------------------- init. flip stack as ADJ(NSET) */
        conn_list _flip  ;
        for (auto _iter  = _nset.head();
                  _iter != _nset.tend();
                ++_iter  )
        {
            if (_mesh.node(*_iter).mark() >= 0)
            {
                for (auto _cell  =
            _CONN._adj2.head()+_CONN._idx2[*_iter+0] ;
                          _cell !=
            _CONN._adj2.head()+_CONN._idx2[*_iter+1] ;
                        ++_cell  )
                {
                if (_cell->_kind == TRIA3_tag)
                {
                if (MARKTRI3( _cell ) != _imrk)
                {
                    MARKTRI3( _cell )  = _imrk ;

                    _flip.push_tail( *_cell) ;
                }
                }
                else
                if (_cell->_kind == QUAD4_tag)
                {
                if (MARKQUAD( _cell ) != _imrk)
                {
                    MARKQUAD( _cell )  = _imrk ;

                    _flip.push_tail( *_cell) ;
                }
                }
                }
            }
        }

    #   ifdef  __use_timers
        _ttoc = _time.now() ;
        _tcpu._init_flip 
                += _tcpu.time_span(_ttic, _ttoc) ;
    #   endif//__use_timers

        flip_core( _geom, _mesh, _hfun, _flip, _mark, 
            _nflp, _opts, _tcpu) ;

    #   undef   MARKQUAD
    #   undef   MARKTRI3
    }

    __static_call
    __normal_call void_type flip_core (
        geom_type &_geom ,  // geometry object
        mesh_type &_mesh ,  // mesh object
        hfun_type &_hfun ,  // spacing object
        conn_list &_flip ,  // list of cells to flip
        mark_list &_mark ,  // sets of node/cell flags
        size_t    &_nflp ,  // number of successful flips
        iter_opts &_opts ,  // user options
        iter_stat &_tcpu    // CPU timers/info
        )
    {
    #   ifdef  __use_timers
        typename std ::chrono::
        high_resolution_clock::time_point  _ttic;
        typename std ::chrono::
        high_resolution_clock::time_point  _ttoc;
        typename std ::chrono::
        high_resolution_clock _time ;

        __unreferenced(_time) ; // why does MSVC need this??
    #   endif//__use_timers

        __unreferenced(_hfun) ;
        __unreferenced(_opts) ;

    #   ifdef  __use_timers
        _ttic = _time.now() ;
    #   endif//__use_timers

    /*--------------------- exhaustive, incremental flips */
        conn_list _next;
        containers::array<flip_data> _pool ;
        uint_list _stencil, _markers;
        size_t _epoch = 0, _pass = 0;

        size_t constexpr _min_batch = 1024 ;
        size_t constexpr _max_batch =16384 ;

        size_t _ncpu = _opts.nprt() ;
    #   ifdef __use_openmp
        bool_type _parallel = _opts.nprt() > +1 ;
    #   else
        bool_type constexpr _parallel = false ;
    #   endif

        auto _enqueue = [&](iptr_type _cell)
        {            
            if (_markers[_cell] == _pass) 
                return ;
            else
                _markers[_cell]  = _pass;

            _next.push_tail(typename
                conn_list::data_type(_cell, TRIA3_tag)) ;
        } ;

        _markers.set_count(_mesh.tri3().count(),
            containers::loose_alloc, size_t(0)) ;

        _stencil.set_count(_mesh.node().count(),
            containers::loose_alloc, size_t(0)) ;

        for ( ; !_flip.empty() ; )
        {
            _pass += 1;

            size_t _head = 0, _size = _flip.count() ;
            for (; _head != _size; )
            {
                auto const _left = _size - _head ;
                auto const _scan = 
                        std::min (_left, _max_batch);

                bool_type const _threaded =  
                    _parallel && _scan >=_min_batch ;

                _epoch += +1 ;

    #           ifdef __use_openmp
                if (_threaded)
                {
    /*--------------------- get flip candidates, parallel */
                _pool.set_count(_scan,
                    containers::loose_alloc, flip_data());

    #           pragma omp parallel num_threads(_ncpu) \
                    default(none) \
                    shared(_geom, _mesh, _mark, _pool, \
                           _flip, _head, _scan)
                {
                    conn_list _conn;
                    conn_filt _hash;
    #               pragma omp for schedule(static)
                    for(auto _ss = 0u; _ss < _scan; ++_ss)
                    {
                        auto&_cell = _flip[_head+_ss] ;
                        auto&_t2t2 = _pool[_ss];
                        _pool[_ss] =  flip_data();

                        auto _cpos = _cell._cell ;
                        auto _epos = _cell._cell % +3 ;

                        if (_cell._kind != TRIA3_tag ||
                            _mesh.tri3(_cpos).mark() < +0)
                            continue ;

                        _t2t2 = select_flip_tri3(_geom,
                            _mesh, _mark. _node, 
                            _cpos, _epos, _conn, _hash,
                             laguerre_flip) ;
                    }
                }
                }
                else
    #           endif
                {
    /*--------------------- get flip candidates, nothread */
                _pool.set_count(_scan,
                    containers::loose_alloc, flip_data());
                {
                    conn_list _conn;
                    conn_filt _hash;
                    for(auto _ss = 0u; _ss < _scan; ++_ss)
                    {
                        auto&_cell = _flip[_head+_ss] ;
                        auto&_t2t2 = _pool[_ss];
                        _pool[_ss] =  flip_data();

                        auto _cpos = _cell._cell ;
                        auto _epos = _cell._cell % +3 ;

                        if (_cell._kind != TRIA3_tag ||
                            _mesh.tri3(_cpos).mark() < +0)
                            continue ;

                        _t2t2 = select_flip_tri3(_geom,
                            _mesh, _mark. _node, 
                            _cpos, _epos, _conn, _hash,
                             laguerre_flip) ;
                    }
                }
                }

                {
    /*--------------------- put flip candidates & requeue */
                conn_list _conn;
                for(auto _ss = 0u; _ss < _scan; ++_ss)
                {
                    auto&_cell = _flip[_head + _ss];
                    auto&_t2t2 = _pool[_ss];

                    auto _cpos = _cell._cell ;

                    if (_cell._kind == TRIA3_tag)
                    {
                        _conn.clear() ;
                        if (_mesh.tri3(_cpos).mark() < +0)
                            continue;

                        if (_t2t2._itri < 0) continue;
                        if (_t2t2._jtri < 0) continue;

                        auto _requeue = false;
                        for (auto _ii : _t2t2._node)
                            if (_stencil[_ii] == _epoch)
                                _requeue = true;

                        if (_requeue)
                        {
                            _enqueue(_t2t2._itri) ;
                            _enqueue(_t2t2._jtri) ;
                            continue;
                        }
                        for (auto _ii : _t2t2._node)
                            _stencil[_ii] = _epoch ;

                        fulfil_flip_t2t2(_mesh, _t2t2, _conn) ;

                        _nflp += +1 ;

                        for (auto _near  = _conn.head(); 
                                  _near != _conn.tend(); 
                                ++_near  )
                            _enqueue(_near->_cell) ;
                    }
                }
                }

                _head += _scan ;
            }
            _flip = std::move(_next) ;
        }

    #   ifdef  __use_timers
        _ttoc = _time.now() ;
        _tcpu._core_flip += _tcpu.time_span(_ttic, _ttoc) ;
    #   endif//__use_timers
    }


