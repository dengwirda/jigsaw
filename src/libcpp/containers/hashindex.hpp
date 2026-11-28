
/*
------------------------------------------------------------
 * a flat hash table.
------------------------------------------------------------
 *
 * HASH-INDEX is a flat hash-table for integer indices,
 * designed or uniqueness queries.
 *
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
 * Last updated: 29 Nov., 2026
 *
 * Copyright 2013-2026
 * Darren Engwirda
 * d.engwirda@gmail.com
 * https://github.com/dengwirda/
 *
------------------------------------------------------------
 */

#   pragma once

#   ifndef __HASH_INDEX__
#   define __HASH_INDEX__

#   include <cstdint>
#   include <limits>
#   include <stdexcept>
#   include <type_traits>
#   include <utility>

#   include "array.hpp"

    namespace containers {

    template <
    typename I = uint64_t,
    typename A = allocators::basic_alloc
             >
    class hash_index
    {
/*------------------------- a flat hash-table for indexes */
    public  :

    typedef I                           data_type ;
    typedef A                           allocator ;

    typedef typename 
            allocator::size_type        size_type ;

    struct item_type
    {
        data_type _data = 0 ;
        uint32_t  _mark = 0 ;
    } ;
    typedef containers::array<
            item_type, allocator>       item_list ;

    static_assert(std::is_integral<data_type>::value &&
        sizeof(data_type)<=sizeof(uint64_t),
        "hash_index requires integer type <= 64 bits");

    private :

    item_list   _lptr ;
    uint32_t    _mark = 0 ;
    size_type   _size = 0 ;

/*--------------------------- codex-derived 64-bit hasher */
    __static_call
    __inline_call uint64_t hash_key (
        uint64_t _key
        )
    {
        _key ^= _key >> 30 ;
        _key *= UINT64_C(0xbf58476d1ce4e5b9) ;
        _key ^= _key >> 27 ;
        _key *= UINT64_C(0x94d049bb133111eb) ;
        _key ^= _key >> 31 ;
        return  _key ;
    }

/*--------------------------- simple linear probing scans */
    __inline_call size_type find_slot (
        item_list const& _list,
        data_type _data
        ) const
    {
        size_type _mask = _list.count() - 1 ;
        size_type _ipos = size_type(hash_key(
            uint64_t(_data))) & _mask ;

        while (_list[_ipos]._mark == _mark &&
               _list[_ipos]._data != _data)
            _ipos = (_ipos + 1) & _mask ;

        return _ipos ;
    }

/*--------------------------- grow table at 50% occupancy */
    __normal_call void_type grow_hash (
        )
    {
        if (_lptr.count() >
            std::numeric_limits<size_type>::max() 
                / 2 / sizeof(item_type))
            throw std::length_error(
                    "hash_index capacity") ;

        item_list _list(_lptr.count() * 2, 
            item_type(), 
            static_cast<allocator const &>(_lptr)) ;

        for (size_type _ii = 0; 
                       _ii < _lptr.count(); ++_ii)
        {
            item_type _item = _lptr[_ii] ;
            if (_item._mark == _mark)
                _list[find_slot(
                    _list, _item._data)] = _item ;
        }

        _lptr = std::move(_list) ;
    }

    public  :

/*--------------------------- simple c'tor/copy/move impl */
    __normal_call hash_index (
        allocator const&_asrc = allocator()
        ) : _lptr(1024, item_type(), _asrc)
    {
        reset() ;
    }

    __inline_call hash_index (
        hash_index const& _src
        ) = default ;

    __inline_call hash_index (
        hash_index&& _src
        ) : _lptr(std::move(_src._lptr)),
            _mark(_src._mark), 
            _size(_src._size)
    {
        _src._mark = 0 ;
        _src._size = 0 ;
    }

    __inline_call hash_index& operator = (
        hash_index const& _src
        ) = default ;

    __inline_call hash_index& operator = (
        hash_index&& _src
        )
    {
        if (this != &_src)
        {
            _lptr = std::move(_src._lptr) ;
            _mark = _src._mark ;
            _src._mark = 0 ;
            _size = _src._size ;
            _src._size = 0 ;
        }
        return *this ;
    }

    __inline_call size_type count (
        ) const
    {   return _size ;
    }

/*------------------------ rolling reset of in-set marker */
    __inline_call void_type reset (
        )
    {
        _mark += 1; 
        _size  = 0;
        if (_mark == 0)
        {
            _lptr.fill(item_type()) ;
            _mark = +1;
        }
    }

    __inline_call void_type clear (
        containers::alloc_types _alloc = 
            containers::loose_alloc
        )
    {
        reset(); _lptr.clear(_alloc) ;
    }

/*-------------------------- scan table for exact matches */
    __inline_call bool_type find (
        data_type const&_data
        ) const
    {
        if (_lptr.empty()) return false ;

        return _lptr[
            find_slot(_lptr, _data)]._mark == _mark ;
    }

    __inline_call bool_type find (
        data_type const&_data,
        data_type      &_same
        ) const
    {
        if (_lptr.empty()) return false ;
        
        size_type _ipos = find_slot(_lptr, _data) ;
        
        if (_lptr[_ipos]._mark != _mark) return false ;
        _same = _lptr[_ipos]._data ;

        return true ;
    }

/*------------------------- insert a unique integer index */
    __inline_call bool_type push (
        data_type const&_data
        )
    {
        if (_lptr.empty())
        {
            _lptr.set_count(1024, 
                containers::tight_alloc, item_type()) ;
            _mark = 1 ;
        }
        size_type _ipos = find_slot(_lptr, _data) ;

        if (_lptr[_ipos]._mark == _mark) return false ;

        if (_size >= _lptr.count() / 2)
        {
            grow_hash() ;
            _ipos = find_slot(_lptr, _data) ;
        }

        _lptr[_ipos]._data = _data ;
        _lptr[_ipos]._mark = _mark ;
        _size += 1;

        return true ;
    }

/*-------------------- remove an index and repair its run */
    __inline_call bool_type _pop (
        data_type const&_data,
        data_type      &_same
        )
    {
        if (!_pop (_data)) return false ;
        _same = _data ;
        return true ;
    }

    __normal_call bool_type _pop (
        data_type const&_data
        )
    {
        if (_lptr.empty()) return false ;

        size_type _hole = find_slot(_lptr, _data) ;
        if (_lptr[_hole]._mark != _mark) return false ;

        size_type _mask = _lptr.count() - 1 ;
        size_type _ipos = (_hole + 1) & _mask ;
        while (_lptr[_ipos]._mark == _mark)
        {
            size_type _home = size_type(hash_key(
                uint64_t(_lptr[_ipos]._data))) & _mask;
            if (((_hole - _home) & _mask) <
                ((_ipos - _home) & _mask))
            {
                _lptr[_hole] = _lptr[_ipos] ;
                _hole = _ipos ;
            }
            _ipos = (_ipos + 1) & _mask ;
        }

        _lptr[_hole]._mark = 0 ;
        _size -= 1;

        return true ;
    }

    } ;


    }

#   endif   //__HASH_INDEX__
