
/*
------------------------------------------------------------
 * AABB-PRED-K: search pred. for AABB-trees in R^k.
------------------------------------------------------------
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
------------------------------------------------------------
 *
 * Last updated: 15 Aug., 2021
 *
 * Copyright 2013-2021
 * Darren Engwirda
 * d.engwirda@gmail.com
 * https://github.com/dengwirda/
 *
------------------------------------------------------------
 */

#   pragma once

#   ifndef __AABB_PRED_K__
#   define __AABB_PRED_K__

    namespace geom_tree {

    template <
    typename R ,
    typename I
             >
    class aabb_pred_node_2
    {
/*---------------------- node-tree intersection predicate */
    public  :

    typedef R                   real_type ;
    typedef I                   iptr_type ;

    iptr_type static constexpr _dims = 2;

    private :

    real_type                  _ppos [ 2] ;

    public  :
/*---------------------------------- construct from _src. */
    __normal_call aabb_pred_node_2 (
    __const_ptr  (real_type) _psrc
        )
    {
        this->_ppos[0] = _psrc[0];
        this->_ppos[1] = _psrc[1];
    }

/*---------------------------------- TRUE if intersection */
    __inline_call bool_type operator() (
    __const_ptr  (real_type) _bmin ,
    __const_ptr  (real_type) _bmax
        ) const
    {
    /*------------------------------ test if bbox overlap */
        return ( geometry::node_rect_2d (
             this->_ppos ,
            _bmin, _bmax) ) ;
    }

    } ;

    template <
    typename R ,
    typename I
             >
    class aabb_pred_node_3
    {
/*---------------------- node-tree intersection predicate */
    public  :

    typedef R                   real_type ;
    typedef I                   iptr_type ;

    iptr_type static constexpr _dims = 3;

    private :

    real_type                  _ppos [ 3] ;

    public  :
/*---------------------------------- construct from _src. */
    __normal_call aabb_pred_node_3 (
    __const_ptr  (real_type) _psrc
        )
    {
        this->_ppos[0] = _psrc[0];
        this->_ppos[1] = _psrc[1];
        this->_ppos[2] = _psrc[2];
    }

/*---------------------------------- TRUE if intersection */
    __inline_call bool_type operator() (
    __const_ptr  (real_type) _bmin ,
    __const_ptr  (real_type) _bmax
        ) const
    {
    /*------------------------------ test if bbox overlap */
        return ( geometry::node_rect_3d (
             this->_ppos ,
            _bmin, _bmax) ) ;
    }

    } ;

    template <
    typename R ,
    typename I
             >
    class aabb_pred_rect_2
    {
/*---------------------- rect-tree intersection predicate */
    public  :

    typedef R                   real_type ;
    typedef I                   iptr_type ;

    iptr_type static constexpr _dims = 2;

    private :

    real_type                  _rmin [ 2] ;
    real_type                  _rmax [ 2] ;

    public  :
/*---------------------------------- construct from _src. */
    __normal_call aabb_pred_rect_2 (
    __const_ptr  (real_type) _asrc ,
    __const_ptr  (real_type) _bsrc
        )
    {
        this->_rmin[0] = _asrc[0];
        this->_rmin[1] = _asrc[1];

        this->_rmax[0] = _bsrc[0];
        this->_rmax[1] = _bsrc[1];
    }

/*---------------------------------- unbounded rect. */
    __inline_call aabb_pred_rect_2 ()
    {
        real_type constexpr _inf =
            std::numeric_limits
                <real_type>::infinity() ;

        this->_rmin[0] = -_inf ;
        this->_rmin[1] = -_inf ;

        this->_rmax[0] = +_inf ;
        this->_rmax[1] = +_inf ;
    }

/*---------------------------------- pad. rect. about A-B */
    template <
    typename      data_type
             >
    __inline_call
    __static_call aabb_pred_rect_2 span (
        data_type const *_asrc ,
        data_type const *_bsrc
        )
    {
        real_type constexpr _inf =
            std::numeric_limits
                <real_type>::infinity() ;

        aabb_pred_rect_2  _rect ;

        _rect._rmin[0] = std::nextafter (
            (real_type) std::min (
            _asrc[0], _bsrc[0]), -_inf) ;
        _rect._rmax[0] = std::nextafter (
            (real_type) std::max (
            _asrc[0], _bsrc[0]), +_inf) ;

        _rect._rmin[1] = std::nextafter (
            (real_type) std::min (
            _asrc[1], _bsrc[1]), -_inf) ;
        _rect._rmax[1] = std::nextafter (
            (real_type) std::max (
            _asrc[1], _bsrc[1]), +_inf) ;

        return  _rect ;
    }

/*---------------------------------- pad. rect. about ball */
    template <
    typename      data_type
             >
    __inline_call
    __static_call aabb_pred_rect_2 ball (
        data_type const *_cmid ,
        data_type        _rsrc
        )
    {
        real_type constexpr _inf =
            std::numeric_limits
                <real_type>::infinity() ;

        aabb_pred_rect_2  _rect ;

        _rsrc = std::abs(_rsrc) ;
        _rect._rmin[0] = std::nextafter (
            (real_type)(
            _cmid[0] - _rsrc  ), -_inf) ;
        _rect._rmax[0] = std::nextafter (
            (real_type)(
            _cmid[0] + _rsrc  ), +_inf) ;

        _rect._rmin[1] = std::nextafter (
            (real_type)(
            _cmid[1] - _rsrc  ), -_inf) ;
        _rect._rmax[1] = std::nextafter (
            (real_type)(
            _cmid[1] + _rsrc  ), +_inf) ;

        return  _rect ;
    }

/*---------------------------------- TRUE if intersection */
    __inline_call bool_type operator() (
    __const_ptr  (real_type) _bmin ,
    __const_ptr  (real_type) _bmax
        ) const
    {
    /*------------------------------ test if bbox overlap */
        return ( geometry::rect_rect_2d (
             this->_rmin ,
             this->_rmax ,
            _bmin, _bmax) ) ;
    }

    } ;

    template <
    typename R ,
    typename I
             >
    class aabb_pred_rect_3
    {
/*---------------------- rect-tree intersection predicate */
    public  :

    typedef R                   real_type ;
    typedef I                   iptr_type ;

    iptr_type static constexpr _dims = 3;

    private :

    real_type                  _rmin [ 3] ;
    real_type                  _rmax [ 3] ;

    public  :
/*---------------------------------- construct from _src. */
    __normal_call aabb_pred_rect_3 (
    __const_ptr  (real_type) _asrc ,
    __const_ptr  (real_type) _bsrc
        )
    {
        this->_rmin[0] = _asrc[0];
        this->_rmin[1] = _asrc[1];
        this->_rmin[2] = _asrc[2];

        this->_rmax[0] = _bsrc[0];
        this->_rmax[1] = _bsrc[1];
        this->_rmax[2] = _bsrc[2];
    }

/*---------------------------------- unbounded rect. */
    __inline_call aabb_pred_rect_3 ()
    {
        real_type constexpr _inf =
            std::numeric_limits
                <real_type>::infinity() ;

        this->_rmin[0] = -_inf ;
        this->_rmin[1] = -_inf ;
        this->_rmin[2] = -_inf ;

        this->_rmax[0] = +_inf ;
        this->_rmax[1] = +_inf ;
        this->_rmax[2] = +_inf ;
    }

/*---------------------------------- pad. rect. about A-B */
    template <
    typename      data_type
             >
    __inline_call
    __static_call aabb_pred_rect_3 span (
        data_type const *_asrc ,
        data_type const *_bsrc
        )
    {
        real_type constexpr _inf =
            std::numeric_limits
                <real_type>::infinity() ;

        aabb_pred_rect_3  _rect ;

        _rect._rmin[0] = std::nextafter (
            (real_type) std::min (
            _asrc[0], _bsrc[0]), -_inf) ;
        _rect._rmax[0] = std::nextafter (
            (real_type) std::max (
            _asrc[0], _bsrc[0]), +_inf) ;

        _rect._rmin[1] = std::nextafter (
            (real_type) std::min (
            _asrc[1], _bsrc[1]), -_inf) ;
        _rect._rmax[1] = std::nextafter (
            (real_type) std::max (
            _asrc[1], _bsrc[1]), +_inf) ;

        _rect._rmin[2] = std::nextafter (
            (real_type) std::min (
            _asrc[2], _bsrc[2]), -_inf) ;
        _rect._rmax[2] = std::nextafter (
            (real_type) std::max (
            _asrc[2], _bsrc[2]), +_inf) ;

        return  _rect ;
    }

/*---------------------------------- pad. rect. about ball */
    template <
    typename      data_type
             >
    __inline_call
    __static_call aabb_pred_rect_3 ball (
        data_type const *_cmid ,
        data_type        _rsrc
        )
    {
        real_type constexpr _inf =
            std::numeric_limits
                <real_type>::infinity() ;

        aabb_pred_rect_3  _rect ;

        _rsrc = std::abs(_rsrc) ;
        _rect._rmin[0] = std::nextafter (
            (real_type)(
            _cmid[0] - _rsrc  ), -_inf) ;
        _rect._rmax[0] = std::nextafter (
            (real_type)(
            _cmid[0] + _rsrc  ), +_inf) ;

        _rect._rmin[1] = std::nextafter (
            (real_type)(
            _cmid[1] - _rsrc  ), -_inf) ;
        _rect._rmax[1] = std::nextafter (
            (real_type)(
            _cmid[1] + _rsrc  ), +_inf) ;

        _rect._rmin[2] = std::nextafter (
            (real_type)(
            _cmid[2] - _rsrc  ), -_inf) ;
        _rect._rmax[2] = std::nextafter (
            (real_type)(
            _cmid[2] + _rsrc  ), +_inf) ;

        return  _rect ;
    }

/*---------------------------------- TRUE if intersection */
    __inline_call bool_type operator() (
    __const_ptr  (real_type) _bmin ,
    __const_ptr  (real_type) _bmax
        ) const
    {
    /*------------------------------ test if bbox overlap */
        return ( geometry::rect_rect_3d (
             this->_rmin ,
             this->_rmax ,
            _bmin, _bmax) ) ;
    }

    } ;

    template <
    typename R ,
    typename I
             >
    class aabb_pred_line_2
    {
/*---------------------- line-tree intersection predicate */
    public  :

    typedef R                   real_type ;
    typedef I                   iptr_type ;

    iptr_type static constexpr _dims = 2;

    private :

    real_type                  _ipos [ 2] ;
    real_type                  _jpos [ 2] ;

    real_type                  _xdiv [ 2] ;

    real_type                  _rmin [ 2] ;
    real_type                  _rmax [ 2] ;

    public  :
/*---------------------------------- construct from _src. */
    __normal_call aabb_pred_line_2 (
    __const_ptr  (real_type) _isrc ,
    __const_ptr  (real_type) _jsrc
        )
    {
        this->_ipos[0] = _isrc[0];
        this->_ipos[1] = _isrc[1];

        this->_jpos[0] = _jsrc[0];
        this->_jpos[1] = _jsrc[1];

        this->_rmin[0] = std::min(
              _isrc[0] , _jsrc[0]) ;
        this->_rmin[1] = std::min(
              _isrc[1] , _jsrc[1]) ;

        this->_rmax[0] = std::max(
              _isrc[0] , _jsrc[0]) ;
        this->_rmax[1] = std::max(
              _isrc[1] , _jsrc[1]) ;

        this->_xdiv[0] =
              _jsrc[0] - _isrc[0];
        this->_xdiv[1] =
              _jsrc[1] - _isrc[1];
    }

/*---------------------------------- TRUE if intersection */
    __inline_call bool_type operator() (
    __const_ptr  (real_type) _bmin ,
    __const_ptr  (real_type) _bmax
        ) const
    {
    /*------------------------------ test if bbox overlap */
        if(!geometry::rect_rect_2d (
             this->_rmin ,
             this->_rmax ,
            _bmin, _bmax))
    /*------------------------------ bbox can't intersect */
            return false ;

    /*------------------------------ test if contain ends */
        if (_bmin[0] <= _ipos[0] &&
            _bmax[0] >= _ipos[0] &&
            _bmin[1] <= _ipos[1] &&
            _bmax[1] >= _ipos[1] )
            return true  ;

        if (_bmin[0] <= _jpos[0] &&
            _bmax[0] >= _jpos[0] &&
            _bmin[1] <= _jpos[1] &&
            _bmax[1] >= _jpos[1] )
            return true  ;

    /*------------------------------ test if line overlap */
        real_type constexpr _inf =
            std::numeric_limits
                <real_type>::infinity() ;

    /*-------------------------------- pad. for round-off */
        real_type constexpr _rtol = 
            (real_type)4 * 
                std::numeric_limits
                    <real_type>::epsilon() ;

        real_type _aval, _bval, _slop ;
        real_type _tmin = -_inf ;
        real_type _tmax = +_inf ;

        if (this->_xdiv[0] != (real_type)0)
        {
            _slop = _rtol * (
                std::abs(_bmin[0]) +
                std::abs(_bmax[0]) +
                std::abs(_ipos[0])) ;

            _aval = (_bmin[0]-_slop-_ipos[0])
                    / this->  _xdiv[0];
            _bval = (_bmax[0]+_slop-_ipos[0])
                    / this->  _xdiv[0];

            _tmin = std::max(_tmin,
            std::min( _aval, _bval )) ;
            _tmax = std::min(_tmax,
            std::max( _aval, _bval )) ;

            if (_tmax<_tmin) return false ;
        }

        if (this->_xdiv[1] != (real_type)0)
        {
            _slop = _rtol * (
                std::abs(_bmin[1]) +
                std::abs(_bmax[1]) +
                std::abs(_ipos[1])) ;

            _aval = (_bmin[1]-_slop-_ipos[1])
                    / this->  _xdiv[1];
            _bval = (_bmax[1]+_slop-_ipos[1])
                    / this->  _xdiv[1];

            _tmin = std::max(_tmin,
            std::min( _aval, _bval )) ;
            _tmax = std::min(_tmax,
            std::max( _aval, _bval )) ;

            if (_tmax<_tmin) return false ;
        }

        if (_tmax<  +0 ) return false ;

        return true ;
    }

    } ;

    template <
    typename R ,
    typename I
             >
    class aabb_pred_line_3
    {
/*---------------------- line-tree intersection predicate */
    public  :

    typedef R                   real_type ;
    typedef I                   iptr_type ;

    iptr_type static constexpr _dims = 3;

    private :

    real_type                  _ipos [ 3] ;
    real_type                  _jpos [ 3] ;

    real_type                  _xdiv [ 3] ;

    real_type                  _rmin [ 3] ;
    real_type                  _rmax [ 3] ;

    public  :
/*---------------------------------- construct from _src. */
    __normal_call aabb_pred_line_3 (
    __const_ptr  (real_type) _isrc ,
    __const_ptr  (real_type) _jsrc
        )
    {
        this->_ipos[0] = _isrc[0];
        this->_ipos[1] = _isrc[1];
        this->_ipos[2] = _isrc[2];

        this->_jpos[0] = _jsrc[0];
        this->_jpos[1] = _jsrc[1];
        this->_jpos[2] = _jsrc[2];

        this->_rmin[0] = std::min(
              _isrc[0] , _jsrc[0]) ;
        this->_rmin[1] = std::min(
              _isrc[1] , _jsrc[1]) ;
        this->_rmin[2] = std::min(
              _isrc[2] , _jsrc[2]) ;

        this->_rmax[0] = std::max(
              _isrc[0] , _jsrc[0]) ;
        this->_rmax[1] = std::max(
              _isrc[1] , _jsrc[1]) ;
        this->_rmax[2] = std::max(
              _isrc[2] , _jsrc[2]) ;

        this->_xdiv[0] =
              _jsrc[0] - _isrc[0];
        this->_xdiv[1] =
              _jsrc[1] - _isrc[1];
        this->_xdiv[2] =
              _jsrc[2] - _isrc[2];
    }

/*---------------------------------- TRUE if intersection */
    __inline_call bool_type operator() (
    __const_ptr  (real_type) _bmin ,
    __const_ptr  (real_type) _bmax
        ) const
    {
    /*------------------------------ test if bbox overlap */
        if(!geometry::rect_rect_3d (
             this->_rmin ,
             this->_rmax ,
            _bmin, _bmax))
    /*------------------------------ bbox can't intersect */
            return false ;

    /*------------------------------ test if contain ends */
        if (_bmin[0] <= _ipos[0] &&
            _bmax[0] >= _ipos[0] &&
            _bmin[1] <= _ipos[1] &&
            _bmax[1] >= _ipos[1] &&
            _bmin[2] <= _ipos[2] &&
            _bmax[2] >= _ipos[2] )
            return true  ;

        if (_bmin[0] <= _jpos[0] &&
            _bmax[0] >= _jpos[0] &&
            _bmin[1] <= _jpos[1] &&
            _bmax[1] >= _jpos[1] &&
            _bmin[2] <= _jpos[2] &&
            _bmax[2] >= _jpos[2] )
            return true  ;

    /*------------------------------ test if line overlap */
        real_type constexpr _inf =
            std::numeric_limits
                <real_type>::infinity() ;

    /*-------------------------------- pad. for round-off */
        real_type constexpr _rtol = 
            (real_type)4 * 
                std::numeric_limits
                    <real_type>::epsilon() ;

        real_type _aval, _bval, _slop ;
        real_type _tmin = -_inf ;
        real_type _tmax = +_inf ;

        if (this->_xdiv[0] != (real_type)0)
        {
            _slop = _rtol * (
                std::abs(_bmin[0]) +
                std::abs(_bmax[0]) +
                std::abs(_ipos[0])) ;

            _aval = (_bmin[0]-_slop-_ipos[0])
                    / this->  _xdiv[0];
            _bval = (_bmax[0]+_slop-_ipos[0])
                    / this->  _xdiv[0];

            _tmin = std::max(_tmin,
            std::min( _aval, _bval )) ;
            _tmax = std::min(_tmax,
            std::max( _aval, _bval )) ;

            if (_tmax<_tmin) return false ;
        }

        if (this->_xdiv[1] != (real_type)0)
        {
            _slop = _rtol * (
                std::abs(_bmin[1]) +
                std::abs(_bmax[1]) +
                std::abs(_ipos[1])) ;

            _aval = (_bmin[1]-_slop-_ipos[1])
                    / this->  _xdiv[1];
            _bval = (_bmax[1]+_slop-_ipos[1])
                    / this->  _xdiv[1];

            _tmin = std::max(_tmin,
            std::min( _aval, _bval )) ;
            _tmax = std::min(_tmax,
            std::max( _aval, _bval )) ;

            if (_tmax<_tmin) return false ;
        }

        if (this->_xdiv[2] != (real_type)0)
        {
            _slop = _rtol * (
                std::abs(_bmin[2]) +
                std::abs(_bmax[2]) +
                std::abs(_ipos[2])) ;

            _aval = (_bmin[2]-_slop-_ipos[2])
                    / this->  _xdiv[2];
            _bval = (_bmax[2]+_slop-_ipos[2])
                    / this->  _xdiv[2];

            _tmin = std::max(_tmin,
            std::min( _aval, _bval )) ;
            _tmax = std::min(_tmax,
            std::max( _aval, _bval )) ;

            if (_tmax<_tmin) return false ;
        }

        if (_tmax<  +0 ) return false ;

        return true ;
    }

    } ;

    template <
    typename R ,
    typename I
             >
    class aabb_pred_flat_3
    {
/*---------------------- flat-tree intersection predicate */
    public  :

    typedef R                   real_type ;
    typedef I                   iptr_type ;

    iptr_type static constexpr _dims = 3;

    private :

    real_type                  _ppos [ 3] ;
    real_type                  _vnrm [ 3] ;
    real_type                  _vabs [ 3] ;
    real_type                  _dval ;

    real_type                  _rmin [ 3] ;
    real_type                  _rmax [ 3] ;

    public  :
/*---------------------------------- construct from _src. */
    __normal_call aabb_pred_flat_3 (
    __const_ptr  (real_type) _psrc ,
    __const_ptr  (real_type) _vsrc ,
    __const_ptr  (real_type) _asrc ,
    __const_ptr  (real_type) _bsrc
        )
    {
        this->_dval =
        geometry::dot_3d(_vsrc, _psrc) ;

        this->_ppos[0] = _psrc[0];
        this->_ppos[1] = _psrc[1];
        this->_ppos[2] = _psrc[2];

        this->_vnrm[0] = _vsrc[0];
        this->_vnrm[1] = _vsrc[1];
        this->_vnrm[2] = _vsrc[2];

        this->_vabs[0] =
               std::abs (_vsrc[0]) ;
        this->_vabs[1] =
               std::abs (_vsrc[1]) ;
        this->_vabs[2] =
               std::abs (_vsrc[2]) ;

        this->_rmin[0] = _asrc[0];
        this->_rmin[1] = _asrc[1];
        this->_rmin[2] = _asrc[2];

        this->_rmax[0] = _bsrc[0];
        this->_rmax[1] = _bsrc[1];
        this->_rmax[2] = _bsrc[2];
    }

/*---------------------------------- TRUE if intersection */
    __normal_call bool_type operator() (
    __const_ptr  (real_type) _bmin ,
    __const_ptr  (real_type) _bmax
        ) const
    {
    /*------------------------------ test if bbox overlap */
        if(!geometry::rect_rect_3d (
             this->_rmin ,
             this->_rmax ,
            _bmin, _bmax))
    /*------------------------------ bbox can't intersect */
            return false ;

    /*------------------------------ check flat intersect */
        real_type _bmid[3] = {
       (real_type) +.5 * _bmin [0] +
       (real_type) +.5 * _bmax [0] ,
       (real_type) +.5 * _bmin [1] +
       (real_type) +.5 * _bmax [1] ,
       (real_type) +.5 * _bmin [2] +
       (real_type) +.5 * _bmax [2] ,
            } ;
        real_type _blen[3] = {
       (real_type) +1. * _bmax [0] -
       (real_type) +1. * _bmid [0] ,
       (real_type) +1. * _bmax [1] -
       (real_type) +1. * _bmid [1] ,
       (real_type) +1. * _bmax [2] -
       (real_type) +1. * _bmid [2] ,
            } ;

        real_type _rval =
        _blen[0] * this->_vabs [0] +
        _blen[1] * this->_vabs [1] +
        _blen[2] * this->_vabs [2] ;

        real_type _sval =
        geometry::dot_3d(_vnrm, _bmid) ;

        _sval -=   this->_dval;

        return std::abs(_sval)<=_rval;
    }

    } ;

    template <
    typename R ,
    typename I
             >
    class aabb_pred_ball_2
    {
/*---------------------- ball-tree intersection predicate */
    public  :

    typedef R                   real_type ;
    typedef I                   iptr_type ;

    iptr_type static constexpr _dims = 2;

    private :

    real_type                  _ppos [ 2] ;
    real_type                  _rsqr ;

    public  :
/*---------------------------------- construct from _src. */
    __normal_call aabb_pred_ball_2 (
    __const_ptr  (real_type) _psrc ,
                  real_type  _rsrc
        )
    {
        this->_ppos[0] = _psrc[0];
        this->_ppos[1] = _psrc[1];

        this->_rsqr    = _rsrc *
                         _rsrc ;
    }

/*---------------------------------- TRUE if intersection */
    __normal_call bool_type operator() (
    __const_ptr  (real_type) _bmin ,
    __const_ptr  (real_type) _bmax
        ) const
    {
        real_type _dsqr = (real_type)+0. ;
        real_type _diff = (real_type)+0. ;

    /*------------------------------ check ball intersect */
        if (this->_ppos[0] < _bmin[0])
        {
            _diff  = _bmin[0] -
               this->_ppos[0] ;

            _dsqr += _diff * _diff ;
        }
        else
        if (this->_ppos[0] > _bmax[0])
        {
            _diff  = _bmax[0] -
               this->_ppos[0] ;

            _dsqr += _diff * _diff ;
        }

        if (this->_ppos[1] < _bmin[1])
        {
            _diff  = _bmin[1] -
               this->_ppos[1] ;

            _dsqr += _diff * _diff ;
        }
        else
        if (this->_ppos[1] > _bmax[1])
        {
            _diff  = _bmax[1] -
               this->_ppos[1] ;

            _dsqr += _diff * _diff ;
        }

        return _dsqr<= this->_rsqr ;
    }

    } ;

    template <
    typename R ,
    typename I
             >
    class aabb_pred_ball_3
    {
/*---------------------- ball-tree intersection predicate */
    public  :

    typedef R                   real_type ;
    typedef I                   iptr_type ;

    iptr_type static constexpr _dims = 3;

    private :

    real_type                  _ppos [ 3] ;
    real_type                  _rsqr ;

    public  :
/*---------------------------------- construct from _src. */
    __normal_call aabb_pred_ball_3 (
    __const_ptr  (real_type) _psrc ,
                  real_type  _rsrc
        )
    {
        this->_ppos[0] = _psrc[0];
        this->_ppos[1] = _psrc[1];
        this->_ppos[2] = _psrc[2];

        this->_rsqr    = _rsrc *
                         _rsrc ;
    }

/*---------------------------------- TRUE if intersection */
    __normal_call bool_type operator() (
    __const_ptr  (real_type) _bmin ,
    __const_ptr  (real_type) _bmax
        ) const
    {
        real_type _dsqr = (real_type)+0. ;
        real_type _diff = (real_type)+0. ;

    /*------------------------------ check ball intersect */
        if (this->_ppos[0] < _bmin[0])
        {
            _diff  = _bmin[0] -
               this->_ppos[0] ;

            _dsqr += _diff * _diff ;
        }
        else
        if (this->_ppos[0] > _bmax[0])
        {
            _diff  = _bmax[0] -
               this->_ppos[0] ;

            _dsqr += _diff * _diff ;
        }

        if (this->_ppos[1] < _bmin[1])
        {
            _diff  = _bmin[1] -
               this->_ppos[1] ;

            _dsqr += _diff * _diff ;
        }
        else
        if (this->_ppos[1] > _bmax[1])
        {
            _diff  = _bmax[1] -
               this->_ppos[1] ;

            _dsqr += _diff * _diff ;
        }

        if (this->_ppos[2] < _bmin[2])
        {
            _diff  = _bmin[2] -
               this->_ppos[2] ;

            _dsqr += _diff * _diff ;
        }
        else
        if (this->_ppos[2] > _bmax[2])
        {
            _diff  = _bmax[2] -
               this->_ppos[2] ;

            _dsqr += _diff * _diff ;
        }

        return _dsqr<= this->_rsqr ;
    }

    } ;


    }

#   endif   //__AABB_PRED_K__



