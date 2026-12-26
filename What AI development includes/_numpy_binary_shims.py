"""_numpy_binary_shims.py -- pure-Python stand-ins for every compiled
(.so/.pyd) extension module that NumPy **1.26.4** imports.

NumPy 1.26.4's Python layer is only a shell around seven compiled
extension modules::

    numpy.core._multiarray_umath        (dtype, ndarray, ufuncs, casts)
    numpy.core._multiarray_tests        (test helpers)
    numpy.core._operand_flag_tests      (test helpers)
    numpy.core._rational_tests          (test helpers)
    numpy.core._simd                    (SIMD dispatch registry)
    numpy.core._struct_ufunc_tests      (test helpers)
    numpy.core._umath_tests             (test helpers)
    numpy.fft._pocketfft_internal       (DFT kernels)
    numpy.linalg.lapack_lite            (LAPACK shim)
    numpy.linalg._umath_linalg          (gufuncs: solve/det/eig/svd/...)
    numpy.random._common                (bit-generator scaffolding)
    numpy.random._bounded_integers      (bounded integer samplers)
    numpy.random._generator             (Generator, default_rng)
    numpy.random._mt19937               (MT19937)
    numpy.random._pcg64                 (PCG64, PCG64DXSM)
    numpy.random._philox                (Philox)
    numpy.random._sfc64                 (SFC64)
    numpy.random.bit_generator          (BitGenerator, SeedSequence)
    numpy.random.mtrand                 (RandomState + legacy aliases)

:func:`install` registers a pure-Python module under each of those names
*before* ``numpy`` is imported, so the normal ``import numpy`` runs on top
of this file in environments that cannot load C extensions (Brython,
Pyodide-less wasm builds, restricted sandboxes, ...).

Usage::

    import _numpy_binary_shims      # registers the shims (automatic)
    import numpy                    # NumPy 1.26.4's own Python sources

The arrays are backed by ordinary Python lists; there is no ``buffer``
protocol, no SIMD and no GIL release.  Everything is O(n) Python-level
work, i.e. this is a *correctness* shim, not a fast one.
"""
from __future__ import annotations

import sys
import math
import cmath
import types
import struct
import itertools
import functools
import operator
import random as _pyrandom
import collections.abc as _cabc

__all__ = ["install", "dtype", "ndarray", "ufunc"]

# ===========================================================================
# Section 0 -- module plumbing
# ===========================================================================

_SHIM_MODULES = {}


def _make_module(fullname, **attrs):
    """Create (or update) ``fullname`` in sys.modules and on its parent."""
    mod = sys.modules.get(fullname)
    if mod is None:
        mod = types.ModuleType(fullname)
        mod.__file__ = "<_numpy_binary_shims>"
        mod.__loader__ = None
        mod.__spec__ = None
        mod.__package__ = fullname.rpartition(".")[0]
        sys.modules[fullname] = mod
        _SHIM_MODULES[fullname] = mod
    for k, v in attrs.items():
        setattr(mod, k, v)
    parent, _, leaf = fullname.rpartition(".")
    if parent:
        pmod = sys.modules.get(parent)
        if pmod is not None:
            try:
                setattr(pmod, leaf, mod)
            except (AttributeError, TypeError):
                pass
    return mod


class _NoValue:
    """Sentinel for "argument not given" (mirrors numpy's ``np._NoValue``)."""

    def __repr__(self):
        return '<no value>'


_NO_VALUE = _NoValue()


def _prod(seq):
    r = 1
    for x in seq:
        r *= x
    return r


def _broadcast_shapes(*shapes):
    shapes = [tuple(s) for s in shapes]
    ndim = max((len(s) for s in shapes), default=0)
    out = []
    for i in range(ndim):
        dim = 1
        for s in shapes:
            if len(s) - ndim + i < 0:
                continue
            d = s[len(s) - ndim + i]
            if d == 1:
                continue
            if dim == 1:
                dim = d
            elif d != dim:
                raise ValueError(
                    "operands could not be broadcast together with shapes %s"
                    % " ".join(str(x) for x in shapes))
        out.append(dim)
    return tuple(out)


def _normalize_axis(axis, ndim):
    if axis is None:
        return None
    axis = operator.index(axis)
    if axis < 0:
        axis += ndim
    if axis < 0 or axis >= ndim:
        raise ValueError("axis %d is out of bounds for array of dimension %d"
                         % (axis, ndim))
    return axis


# ===========================================================================
# Section 1 -- dtype
# ===========================================================================
import re

#: canonical numpy typenum, used for ``dtype.num`` / ``sctypeDict``
_NUM = {
    '?': 0, 'b': 1, 'B': 2, 'h': 3, 'H': 4, 'i': 5, 'I': 6, 'l': 7, 'L': 8,
    'q': 7, 'Q': 8, 'e': 23, 'f': 11, 'd': 12, 'g': 13,
    'F': 14, 'D': 15, 'G': 16, 'O': 17, 'S': 18, 'U': 19, 'V': 20,
    'M': 21, 'm': 22,
}
_SIZE = {
    '?': 1, 'b': 1, 'B': 1, 'h': 2, 'H': 2, 'i': 4, 'I': 4, 'l': 8, 'L': 8,
    'q': 8, 'Q': 8, 'e': 2, 'f': 4, 'd': 8, 'g': 16,
    'F': 8, 'D': 16, 'G': 32, 'O': 8, 'S': 0, 'U': 0, 'V': 0,
    'M': 8, 'm': 8,
}
_NAME = {
    '?': 'bool', 'b': 'int8', 'B': 'uint8', 'h': 'int16', 'H': 'uint16',
    'i': 'int32', 'I': 'uint32', 'l': 'int64', 'L': 'uint64',
    'q': 'int64', 'Q': 'uint64', 'e': 'float16', 'f': 'float32',
    'd': 'float64', 'g': 'longdouble', 'F': 'complex64', 'D': 'complex128',
    'G': 'clongdouble', 'O': 'object', 'S': 'bytes', 'U': 'str',
    'V': 'void', 'M': 'datetime64', 'm': 'timedelta64',
}
_ABSTRACT = {
    '?': 'b', 'b': 'i', 'h': 'i', 'i': 'i', 'l': 'i', 'q': 'i',
    'B': 'u', 'H': 'u', 'I': 'u', 'L': 'u', 'Q': 'u',
    'e': 'f', 'f': 'f', 'd': 'f', 'g': 'f',
    'F': 'c', 'D': 'c', 'G': 'c',
    'S': 'S', 'U': 'U', 'O': 'O', 'V': 'V', 'M': 'M', 'm': 'm',
}
#: alias spellings accepted by ``np.dtype(...)``
_ALIASES = {
    'bool': '?', 'bool_': '?', 'bool8': '?', 'b1': '?',
    'byte': 'b', 'int8': 'b', 'i1': 'b', 'b': 'b',
    'ubyte': 'B', 'uint8': 'B', 'u1': 'B', 'B': 'B',
    'short': 'h', 'int16': 'h', 'i2': 'h', 'h': 'h',
    'ushort': 'H', 'uint16': 'H', 'u2': 'H', 'H': 'H',
    'intc': 'i', 'int32': 'i', 'i4': 'i', 'i': 'i',
    'uintc': 'I', 'uint32': 'I', 'u4': 'I', 'I': 'I',
    'int_': 'l', 'intp': 'l', 'long': 'l', 'int64': 'l', 'i8': 'l',
    'l': 'l', 'longlong': 'l',
    'uint': 'L', 'uintp': 'L', 'ulong': 'L', 'uint64': 'L', 'u8': 'L',
    'L': 'L', 'ulonglong': 'L',
    'half': 'e', 'float16': 'e', 'f2': 'e',
    'single': 'f', 'float32': 'f', 'f4': 'f',
    'double': 'd', 'float64': 'd', 'f8': 'd', 'float_': 'd', 'float': 'd',
    'longdouble': 'g', 'longfloat': 'g', 'float128': 'g', 'f16': 'g',
    'csingle': 'F', 'singlecomplex': 'F', 'complex64': 'F', 'c8': 'F',
    'cdouble': 'D', 'complex128': 'D', 'c16': 'D', 'complex_': 'D',
    'cfloat': 'D', 'complex': 'D',
    'clongdouble': 'G', 'longcomplex': 'G', 'c32': 'G',
    'object': 'O', 'object_': 'O', 'O': 'O', 'P': 'O',
    'bytes': 'S', 'bytes_': 'S', 'string_': 'S', 'string': 'S', 'a': 'S',
    'S': 'S',
    'str': 'U', 'str_': 'U', 'unicode_': 'U', 'unicode': 'U', 'U': 'U',
    'void': 'V', 'V': 'V',
    'datetime64': 'M', 'M8': 'M', 'M': 'M',
    'timedelta64': 'm', 'm8': 'm', 'm': 'm',
}
_CHAR_NORMALIZE = {'q': 'l', 'Q': 'L'}
_TYPE_TO_CHAR = {}          # filled in after the scalar classes exist
_CHAR_TO_TYPE = {}          # ditto
_CTYPES_CHARS = None
_BUILTIN_TYPE_CHARS = {float: 'd', int: 'l', complex: 'D', bool: '?',
                       bytes: 'S', str: 'U', object: 'O'}


def _ctypes_char(cls):
    """Map a ``ctypes`` scalar type onto a NumPy typestr char."""
    global _CTYPES_CHARS
    if _CTYPES_CHARS is None:
        try:
            import ctypes
        except ImportError:
            _CTYPES_CHARS = {}
        else:
            _CTYPES_CHARS = {
                ctypes.c_bool: '?', ctypes.c_char: 'S1',
                ctypes.c_wchar: 'U1', ctypes.c_byte: 'b',
                ctypes.c_ubyte: 'B', ctypes.c_short: 'h',
                ctypes.c_ushort: 'H', ctypes.c_int: 'i',
                ctypes.c_uint: 'I', ctypes.c_long: 'l',
                ctypes.c_ulong: 'L', ctypes.c_longlong: 'l',
                ctypes.c_ulonglong: 'L', ctypes.c_float: 'f',
                ctypes.c_double: 'd', ctypes.c_longdouble: 'g',
                ctypes.py_object: 'O',
            }
    return _CTYPES_CHARS.get(cls)


class _DocPlaceholder:
    """Stand-in for a compiled attribute that only exists to carry a docstring."""

    def __init__(self, name, owner):
        self.__name__ = name
        self.__doc__ = None
        self._owner = owner

    def __repr__(self):
        return '<%s.%s (shim)>' % (self._owner.__name__, self.__name__)

    def __call__(self, *args, **kwargs):
        raise AttributeError("%s.%s is not implemented by the pure-python shim"
                             % (self._owner.__name__, self.__name__))

    def __get__(self, obj, owner=None):
        return self

    def __bool__(self):
        return True

    def __len__(self):
        return 0

    def __iter__(self):
        return iter(())

    def __eq__(self, other):
        return (isinstance(other, _DocPlaceholder)
                and other.__name__ == self.__name__)

    def __hash__(self):
        return hash(('_DocPlaceholder', self.__name__))


class _DocMeta(type):
    """Metaclass letting ``numpy.add_newdoc`` probe attributes we do not have."""

    # numpy pickles dtype *classes* through ``copyreg``; report them as
    # modern (non-legacy) so they are pickled by name
    _legacy = False

    _doc_only_dunders = frozenset((
        "__array__", "__array_finalize__", "__array_interface__",
        "__array_prepare__", "__array_priority__", "__array_struct__",
        "__array_wrap__", "__class_getitem__", "__copy__", "__deepcopy__",
        "__dlpack__", "__dlpack_device__", "__reduce__", "__setstate__"))

    def __getattr__(cls, name):
        if name.startswith("__") and name.endswith("__") and \
                name not in _DocMeta._doc_only_dunders:
            raise AttributeError(name)
        return _DocPlaceholder(name, cls)


class dtype(metaclass=_DocMeta):
    """A minimalist stand-in for ``numpy.dtype``."""

    _cache = {}

    # class-level defaults (numpy exposes these on the type as well)
    type = None
    kind = 'O'
    itemsize = 8
    name = 'object'
    str = '|O'
    num = 17
    byteorder = '|'
    char = 'O'
    _legacy = False
    descr = [('', '|O')]
    fields = None
    names = None
    subdtype = None
    shape = ()
    ndim = 0
    hasobject = True
    isbuiltin = 1
    isnative = True
    isalignedstruct = False
    alignment = 8
    flags = 0
    metadata = None
    base = None

    def __new__(cls, spec=None, align=False, copy=False):
        if isinstance(spec, dtype):
            if copy:
                return cls._clone(spec)
            return spec
        if spec is None:
            spec = 'd'
        if spec is cls:
            return cls('O')
        if isinstance(spec, type):
            char = _TYPE_TO_CHAR.get(spec)
            if char is None:
                char = _ctypes_char(spec)
            if char is None:
                char = _BUILTIN_TYPE_CHARS.get(spec)
            if char is None:
                for base, bchar in _CHAR_TO_TYPE.items():
                    try:
                        if issubclass(spec, base):
                            char = _CHAR_TO_TYPE_REV.get(base, 'O')
                            break
                    except TypeError:
                        pass
            if char is None:
                raise TypeError("Cannot interpret '%r' as a data type" % (spec,))
            spec = char
        if isinstance(spec, (tuple, list)) and not isinstance(spec, str):
            return cls._from_sequence(spec, align=align)
        if isinstance(spec, dict):
            return cls._from_dict(spec, align=align)
        if not isinstance(spec, str):
            try:
                spec = type(spec).__name__
            except Exception:
                raise TypeError("Cannot interpret '%r' as a data type" % (spec,))
        char, byteorder, extra, subdtype, unit = _parse_typestr(spec)
        char = _CHAR_NORMALIZE.get(char, char)
        key = (char, byteorder, extra, unit, subdtype and subdtype[0].str,
               subdtype and subdtype[1])
        cached = cls._cache.get(key)
        if cached is not None and not copy:
            return cached
        obj = object.__new__(cls)
        obj._char = char
        obj.char = char
        obj.kind = _ABSTRACT.get(char, 'O')
        obj.byteorder = byteorder
        obj._extra = extra
        obj._unit = unit
        obj.subdtype = subdtype
        if subdtype is not None:
            obj.itemsize = subdtype[0].itemsize * int(_prod(subdtype[1]))
        elif char in 'SU':
            obj.itemsize = extra * (4 if char == 'U' else 1)
        else:
            obj.itemsize = _SIZE.get(char, 8)
        if char in 'SU':
            bits = obj.itemsize * (32 if char == 'U' else 8)
            obj.name = ('str' if char == 'U' else 'bytes') + str(bits)
        elif char in 'Mm':
            obj.name = _NAME[char] + ('[%s]' % unit if unit else '')
        else:
            obj.name = _NAME.get(char, 'object')
        obj.str = byteorder + char + str(obj.itemsize)
        obj.num = _NUM.get(char, 17)
        obj.type = _CHAR_TO_TYPE.get(char, object)
        obj.descr = [(obj.name, obj.str)]
        obj.names = None
        obj.fields = None
        obj.shape = ()
        obj.ndim = 0
        obj.hasobject = (char == 'O')
        obj.isbuiltin = 1 if subdtype is None else 0
        obj.isnative = byteorder in ('=', '|', '<') and _BIG_ENDIAN_OK
        obj.alignment = obj.itemsize
        obj.flags = 0
        obj.metadata = None
        obj.base = subdtype[0] if subdtype else obj
        obj.isalignedstruct = False
        cls._cache[key] = obj
        return obj

    # -- construction helpers ------------------------------------------------
    @classmethod
    def _clone(cls, other):
        obj = object.__new__(cls)
        obj.__dict__.update(other.__dict__)
        return obj

    @classmethod
    def _from_sequence(cls, seq, align=False):
        """``dtype([('a', 'i4'), ...])`` or ``dtype(('f8', (2, 3)))``."""
        if len(seq) == 2 and isinstance(seq[1], (tuple, list)) and \
                isinstance(seq[0], (str, dtype, type)) and \
                not (isinstance(seq[0], str) and "," in seq[0]):
            return cls._subarray(cls(seq[0]), tuple(seq[1]))
        fields = []
        names = []
        for item in seq:
            if isinstance(item, str):
                name, fmt = item, 'f8'
            elif len(item) == 2:
                name, fmt = item
            else:
                name, fmt, shape = item
                fmt = cls._subarray(cls(fmt), tuple(shape))
            fields.append((name, cls(fmt)))
            names.append(name)
        return cls._struct(names, fields, align=align)

    @classmethod
    def _from_dict(cls, spec, align=False):
        names = list(spec['names'])
        formats = spec['formats']
        offsets = spec.get('offsets')
        titles = spec.get('titles')
        itemsize = spec.get('itemsize')
        pairs = []
        for i, name in enumerate(names):
            fmt = formats[i] if isinstance(formats, (list, tuple)) else formats
            pairs.append((name, cls(fmt)))
        obj = cls._struct(names, pairs, align=align, offsets=offsets,
                          titles=titles)
        if itemsize is not None:
            obj.itemsize = int(itemsize)
            obj.str = '|V%d' % obj.itemsize
            obj.name = 'void%d' % (obj.itemsize * 8)
        return obj

    @classmethod
    def _subarray(cls, base, shape):
        obj = object.__new__(cls)
        obj.__dict__.update(base.__dict__)
        obj.subdtype = (base, tuple(shape))
        obj.shape = tuple(shape)
        obj.ndim = len(shape)
        obj.itemsize = base.itemsize * int(_prod(shape))
        obj.base = base
        obj.isbuiltin = 0
        obj.descr = [(base.name, base.str + ''.join(str(s) for s in shape))]
        obj.str = base.str
        return obj

    @classmethod
    def _struct(cls, names, pairs, align=False, offsets=None, titles=None):
        obj = object.__new__(cls)
        offset = 0
        fields = {}
        descr = []
        for i, (name, field_dtype) in enumerate(pairs):
            if offsets is not None:
                offset = int(offsets[i])
            title = None if titles is None else titles[i]
            fields[name] = (field_dtype, offset, title)
            descr.append((name, field_dtype.str))
            offset = fields[name][1] + field_dtype.itemsize
        obj._char = 'V'
        obj.kind = 'V'
        obj.byteorder = '|'
        obj._extra = 0
        obj._unit = None
        obj.subdtype = None
        obj.itemsize = offset
        obj.fields = fields
        obj.names = tuple(names)
        obj.name = 'void%d' % (offset * 8)
        obj.str = '|V%d' % offset
        obj.num = 20
        obj.type = void
        obj.descr = descr
        obj.shape = ()
        obj.ndim = 0
        obj.hasobject = any(f[0].hasobject for f in fields.values())
        obj.isbuiltin = 0
        obj.isnative = True
        obj.isalignedstruct = bool(align)
        obj.alignment = max((f[0].alignment for f in fields.values()),
                            default=1) if align else 1
        obj.flags = 0
        obj.metadata = None
        obj.base = obj
        return obj

    # -- protocol -----------------------------------------------------------
    @property
    def char2(self):
        return self._abstract_char

    @property
    def _abstract_char(self):
        return _ABSTRACT.get(self._char, 'O')

    def newbyteorder(self, new_order='S'):
        if new_order == 'S':
            new_order = '<' if _SYS_LITTLE_ENDIAN else '>'
        if new_order == 'N':
            new_order = '='
        if self.fields is not None:
            return dtype(self.descr)
        base = self.subdtype[0] if self.subdtype else self
        out = dtype(new_order + base._char + (str(base._extra) if base._char in 'SUV' else ''))
        if self.subdtype:
            out = dtype._subarray(out, self.subdtype[1])
        return out

    def __repr__(self):
        if self.fields is not None:
            return "dtype(%s)" % _struct_repr(self)
        if self.subdtype is not None:
            return "dtype(('%s', %r))" % (self.subdtype[0].name,
                                          self.subdtype[1])
        return "dtype(%r)" % self.name

    def __str__(self):
        if self.fields is not None:
            return _struct_repr(self)
        if self.subdtype is not None:
            return str(self.subdtype[0]) + str(self.subdtype[1])
        if self.kind in 'SU' or not self.isnative:
            return self.str
        return self.name

    def __eq__(self, other):
        try:
            other = dtype(other)
        except Exception:
            return NotImplemented
        return self.str == other.str and self.descr == other.descr

    def __ne__(self, other):
        result = self.__eq__(other)
        if result is NotImplemented:
            return result
        return not result

    def __hash__(self):
        return hash((self.str, tuple(map(str, self.descr))))

    def __reduce__(self):
        return (dtype, (self.str,))

    def __class_getitem__(cls, item):
        return types.GenericAlias(cls, item)

    def __lt__(self, other):
        return id(self) < id(other)

    def __gt__(self, other):
        return id(self) > id(other)


def _struct_repr(dt):
    parts = []
    for n in dt.names:
        fdt, off, title = dt.fields[n]
        parts.append("(%r, %r)" % (n, fdt.name if fdt.subdtype is None
                                   else (fdt.subdtype[0].name, fdt.subdtype[1])))
    return "[" + ", ".join(parts) + "]"


import sys as _sys
_SYS_LITTLE_ENDIAN = _sys.byteorder == 'little'
_BIG_ENDIAN_OK = True


def _parse_typestr(spec):
    """Return ``(char, byteorder, extra, subdtype, unit)`` for a typestring."""
    s = spec.strip()
    byteorder = '='
    if s and s[0] in '<>=|':
        byteorder = s[0]
        s = s[1:]
    if not s:
        raise TypeError("Cannot interpret %r as a data type" % (spec,))
    # datetime64 / timedelta64 with an optional explicit unit.  Accept
    # both NumPy's canonical spellings (M8[D], m8[ms]) and its public
    # long names (datetime64[D], timedelta64[ms]).
    m = re.match(r'^(datetime64|timedelta64)(\[[^\]]+\])?$', s,
                 flags=re.IGNORECASE)
    if m:
        char = 'M' if m.group(1).lower() == 'datetime64' else 'm'
        unit = m.group(2)[1:-1] if m.group(2) else None
        if unit and ',' in unit:
            unit = unit.split(',')[0].strip()
        return char, byteorder, 0, None, unit
    m = re.match(r'^([Mm])8?(\[[^\]]+\])?$', s)
    if m:
        char = 'M' if m.group(1) == 'M' else 'm'
        unit = m.group(2)[1:-1] if m.group(2) else None
        if unit and ',' in unit:
            unit = unit.split(',')[0].strip()
        return char, byteorder, 0, None, unit
    # pointer-sized integers (intp / uintp)
    if s in ('p', 'P'):
        return ('l' if s == 'p' else 'L'), byteorder, 0, None, None
    # unsized flexible dtypes: S, U, V
    if len(s) == 1 and s in 'SUV':
        return s, '|', 0, None, None
    # sized string / bytes / void: S10, U20, a4, V8
    m = re.match(r'^([SUaV])(\d+)$', s)
    if m:
        char = {'a': 'S'}.get(m.group(1), m.group(1))
        return char, '|', int(m.group(2)), None, None
    # short codes with an explicit item size: i4, f8, c16, b1, u1
    m = re.match(r'^([?bBiuhHIlLqQefdgDFGOMm])(\d+)?$', s)
    if m:
        char = m.group(1)
        size = m.group(2)
        if size is not None:
            n = int(size)
            char = _char_for_size(char, n)
        return char, byteorder, 0, None, None
    low = s.lower()
    if low in _ALIASES:
        char = _ALIASES[low]
        return char, byteorder if byteorder != '=' else '=', 0, None, None
    if low in _NAME.values():
        for c, nm in _NAME.items():
            if nm == low:
                return c, byteorder, 0, None, None
    raise TypeError("data type %r not understood" % (spec,))


def _char_for_size(char, nbytes):
    table = {
        '?': {1: '?'},
        'b': {1: 'b', 2: 'h', 4: 'i', 8: 'l'},
        'i': {1: 'b', 2: 'h', 4: 'i', 8: 'l'},
        'u': {1: 'B', 2: 'H', 4: 'I', 8: 'L'},
        'f': {2: 'e', 4: 'f', 8: 'd', 16: 'g'},
        'c': {8: 'F', 16: 'D', 32: 'G'},
        'S': {}, 'U': {}, 'V': {},
    }.get(char)
    if table is None:
        table = {
            'B': {1: 'B', 2: 'H', 4: 'I', 8: 'L'},
            'h': {2: 'h'}, 'H': {2: 'H'}, 'I': {4: 'I'}, 'l': {8: 'l'},
            'L': {8: 'L'}, 'q': {8: 'l'}, 'Q': {8: 'L'},
            'e': {2: 'e'}, 'd': {8: 'd'}, 'g': {8: 'g', 16: 'g'},
            'D': {16: 'D'}, 'F': {8: 'F'}, 'G': {16: 'D', 32: 'G'},
            'O': {8: 'O'}, 'M': {8: 'M'}, 'm': {8: 'm'},
        }.get(char, {})
    if nbytes in table:
        return table[nbytes]
    raise TypeError("data type not understood (bad size %d for %r)"
                    % (nbytes, char))


# ===========================================================================
# Section 2 -- scalar type hierarchy
# ===========================================================================
class generic(metaclass=_DocMeta):
    """Base class of every NumPy scalar (``np.generic``)."""

    ndim = 0
    shape = ()
    size = 1
    strides = ()
    itemsize = 8
    dtype = dtype('O')
    __array_priority__ = 0.0

    def item(self):
        return self._pyvalue()

    def tolist(self):
        return self._pyvalue()

    def _pyvalue(self):
        return self

    def tobytes(self):
        return _encode_value(self, self.dtype)

    tostring = tobytes

    @property
    def nbytes(self):
        return self.dtype.itemsize

    @property
    def real(self):
        return self

    @property
    def imag(self):
        return type(self)(0)

    def conj(self):
        return self

    conjugate = conj

    def astype(self, dt, order='K', casting='unsafe', subok=True, copy=True):
        return _cast_scalar(self, dtype(dt))

    def __array__(self, dtype=None, copy=None):
        return array(self, dtype=dtype)

    def __format__(self, spec):
        if spec:
            return format(self._pyvalue(), spec)
        return str(self)

    def __reduce__(self):
        return (scalar, (self.dtype, self._pyvalue()))

    def __class_getitem__(cls, item):
        return types.GenericAlias(cls, item)

    def newbyteorder(self, new_order='S'):
        return self

    def tobytes(self):
        return array(self, dtype=self.dtype).tobytes()

    def view(self, dtype=None, type=None):
        out = array(self, dtype=dtype)
        if type is not None:
            return out.view(type=type)
        return out

    def __len__(self):
        raise TypeError("len() of unsized object")

    def __iter__(self):
        raise TypeError("iteration over a 0-d array")


class number(generic):
    pass


class integer(number):
    pass


class signedinteger(integer):
    pass


class unsignedinteger(integer):
    pass


class inexact(number):
    pass


class floating(inexact):
    pass


class complexfloating(inexact):
    pass


class flexible(generic):
    pass


class character(flexible):
    pass


class bool_(generic, int):
    dtype = dtype('?')
    kind = 'b'

    def __new__(cls, value=False):
        out = _as_array_ctor(value, '?')
        if out is not None:
            return out
        return int.__new__(cls, 1 if value else 0)

    def __repr__(self):
        return str(bool(self))

    def __str__(self):
        return str(bool(self))

    def _pyvalue(self):
        return bool(self)

    def __invert__(self):
        return bool_(not bool(self))

    def __and__(self, other):
        return bool_(bool(self) and bool(other))

    def __or__(self, other):
        return bool_(bool(self) or bool(other))

    def __xor__(self, other):
        return bool_(bool(self) != bool(other))

    @property
    def real(self):
        return self

    @property
    def imag(self):
        return bool_(False)


def _wrap_int(value, bits, unsigned):
    value = int(value)
    if unsigned:
        if 0 <= value < (1 << bits):
            return value
        return value % (1 << bits)
    if -(1 << (bits - 1)) <= value < (1 << (bits - 1)):
        return value
    value &= (1 << bits) - 1
    if value >= (1 << (bits - 1)):
        value -= (1 << bits)
    return value


def _as_array_ctor(value, char):
    """NumPy scalar types double as array constructors for sequences."""
    if isinstance(value, (list, tuple)) or \
            (isinstance(value, ndarray) and value.ndim != 0):
        return array(value, dtype=char)
    return None


def _make_int_type(name, char, unsigned, bits, parent):
    def __new__(cls, value=0):
        out = _as_array_ctor(value, char)
        if out is not None:
            return out
        return int.__new__(cls, _wrap_int(value, bits, unsigned))

    cls = type(parent)(name, (parent, int), {
        '__new__': __new__,
        '_pyvalue': lambda self: int(self),
        '__module__': 'numpy',
        '__qualname__': name,
        'dtype': dtype(char),
        'kind': 'u' if unsigned else 'i',
        'itemsize': dtype(char).itemsize,
    })
    return cls


int8 = _make_int_type('int8', 'b', False, 8, signedinteger)
int16 = _make_int_type('int16', 'h', False, 16, signedinteger)
int32 = _make_int_type('int32', 'i', False, 32, signedinteger)
int64 = _make_int_type('int64', 'l', False, 64, signedinteger)
uint8 = _make_int_type('uint8', 'B', True, 8, unsignedinteger)
uint16 = _make_int_type('uint16', 'H', True, 16, unsignedinteger)
uint32 = _make_int_type('uint32', 'I', True, 32, unsignedinteger)
uint64 = _make_int_type('uint64', 'L', True, 64, unsignedinteger)
byte = int8
ubyte = uint8
short = int16
ushort = uint16
intc = int32
uintc = uint32
int_ = int64
uint = uint64
intp = int64
uintp = uint64
longlong = int64
ulonglong = uint64


def _make_float_type(name, char):
    def __new__(cls, value=0.0):
        out = _as_array_ctor(value, char)
        if out is not None:
            return out
        return float.__new__(cls, float(value))

    cls = type(floating)(name, (floating, float), {
        '__new__': __new__,
        '_pyvalue': lambda self: float(self),
        '__module__': 'numpy',
        '__qualname__': name,
        'dtype': dtype(char),
        'kind': 'f',
        'itemsize': dtype(char).itemsize,
    })
    cls.__truediv__ = lambda self, other: cls(_safe_div(float(self),
                                                        _py_value(other)))
    cls.__rtruediv__ = lambda self, other: cls(_safe_div(_py_value(other),
                                                         float(self)))
    return cls


float16 = _make_float_type('float16', 'e')
float32 = _make_float_type('float32', 'f')
float64 = _make_float_type('float64', 'd')
longdouble = float64
half = float16
single = float32
double = float64


def _make_complex_type(name, char):
    def __new__(cls, value=0j):
        out = _as_array_ctor(value, char)
        if out is not None:
            return out
        return complex.__new__(cls, complex(value))

    cls = type(complexfloating)(name, (complexfloating, complex), {
        '__new__': __new__,
        '_pyvalue': lambda self: complex(self),
        '__module__': 'numpy',
        '__qualname__': name,
        'dtype': dtype(char),
        'kind': 'c',
        'itemsize': dtype(char).itemsize,
    })
    cls.__truediv__ = lambda self, other: cls(_safe_div(complex(self),
                                                        _py_value(other)))
    cls.__rtruediv__ = lambda self, other: cls(_safe_div(_py_value(other),
                                                         complex(self)))
    cls.real = property(lambda self: float64(complex(self).real))
    cls.imag = property(lambda self: float64(complex(self).imag))
    cls.conj = lambda self: cls(complex(self).conjugate())
    cls.conjugate = cls.conj
    return cls


complex64 = _make_complex_type('complex64', 'F')
complex128 = _make_complex_type('complex128', 'D')
clongdouble = complex128
csingle = complex64
cdouble = complex128


class bytes_(character, bytes):
    dtype = dtype('S')
    kind = 'S'

    def __new__(cls, value=b''):
        if isinstance(value, str):
            value = value.encode()
        elif not isinstance(value, bytes):
            value = bytes(value)
        return bytes.__new__(cls, value)

    def __repr__(self):
        return repr(bytes(self))

    def __str__(self):
        return str(bytes(self))

    def _pyvalue(self):
        return bytes(self)


string_ = bytes_


class str_(character, str):
    dtype = dtype('U')
    kind = 'U'

    def __new__(cls, value=''):
        return str.__new__(cls, str(value))

    def __repr__(self):
        return repr(str(self))

    def __str__(self):
        return str.__str__(self)

    def _pyvalue(self):
        return str(self)


unicode_ = str_


class void(flexible):
    dtype = dtype('V')
    kind = 'V'

    def __init__(self, value=b''):
        if isinstance(value, (bytes, tuple)):
            self._value = value
        else:
            self._value = bytes(value)

    def _pyvalue(self):
        return self._value

    def __repr__(self):
        return repr(self._value)

    def __eq__(self, other):
        if isinstance(other, void):
            other = other._value
        return self._value == other

    def __hash__(self):
        return hash(self._value)


class object_(generic):
    dtype = dtype('O')
    kind = 'O'

    def __init__(self, value=None):
        self._value = value

    def _pyvalue(self):
        return self._value

    def __repr__(self):
        return repr(self._value)

    def __str__(self):
        return str(self._value)

    def __eq__(self, other):
        if isinstance(other, generic):
            other = other._pyvalue()
        return self._value == other

    def __hash__(self):
        try:
            return hash(self._value)
        except TypeError:
            return id(self._value)


_NAT = -(1 << 63)

_UNIT_AS = {
    'Y': 365 * 24 * 3600 * 10 ** 18,
    'M': 30 * 24 * 3600 * 10 ** 18,
    'W': 7 * 24 * 3600 * 10 ** 18,
    'D': 24 * 3600 * 10 ** 18,
    'h': 3600 * 10 ** 18,
    'm': 60 * 10 ** 18,
    's': 10 ** 18,
    'ms': 10 ** 15,
    'us': 10 ** 12,
    'ns': 10 ** 9,
    'ps': 10 ** 6,
    'fs': 10 ** 3,
    'as': 1,
}


class timedelta64(generic):
    kind = 'm'

    def __init__(self, value=0, unit='D'):
        if isinstance(value, timedelta64):
            unit = value.dtype._unit or unit
            value = value._value
        elif isinstance(value, str):
            value = _parse_timedelta_string(value)
        self.dtype = dtype('m8[%s]' % unit)
        self._value = int(round(value)) if isinstance(value, float) else int(value)

    def _pyvalue(self):
        return self._value

    def __int__(self):
        return int(self._value)

    def __float__(self):
        return float(self._value)

    def __index__(self):
        return int(self._value)

    def __bool__(self):
        return bool(self._value)

    def __hash__(self):
        return hash((self._value, self.dtype._unit))

    def __repr__(self):
        return 'numpy.timedelta64(%d,%r)' % (self._value, self.dtype._unit)

    def __str__(self):
        return _format_timedelta(self._value, self.dtype._unit)

    def _as_unit(self, unit):
        if unit is None or unit == self.dtype._unit:
            return self
        factor = _UNIT_AS[self.dtype._unit] / _UNIT_AS[unit]
        value = self._value * factor
        return timedelta64(int(value), unit)

    def _cmp_value(self, other):
        if isinstance(other, timedelta64):
            return other._as_unit(self.dtype._unit)._value
        return int(other)

    def __eq__(self, other):
        try:
            return self._value == self._cmp_value(other)
        except Exception:
            return NotImplemented

    def __lt__(self, other):
        return self._value < self._cmp_value(other)

    def __le__(self, other):
        return self._value <= self._cmp_value(other)

    def __gt__(self, other):
        return self._value > self._cmp_value(other)

    def __ge__(self, other):
        return self._value >= self._cmp_value(other)

    def __add__(self, other):
        if isinstance(other, timedelta64):
            other = other._as_unit(self.dtype._unit)
            return timedelta64(self._value + other._value, self.dtype._unit)
        if isinstance(other, (int, float)):
            return timedelta64(self._value + other, self.dtype._unit)
        return NotImplemented

    __radd__ = __add__

    def __sub__(self, other):
        if isinstance(other, timedelta64):
            other = other._as_unit(self.dtype._unit)
            return timedelta64(self._value - other._value, self.dtype._unit)
        if isinstance(other, (int, float)):
            return timedelta64(self._value - other, self.dtype._unit)
        return NotImplemented

    def __rsub__(self, other):
        if isinstance(other, (int, float)):
            return timedelta64(other - self._value, self.dtype._unit)
        return NotImplemented

    def __neg__(self):
        return timedelta64(-self._value, self.dtype._unit)

    def __abs__(self):
        return timedelta64(abs(self._value), self.dtype._unit)

    def __mul__(self, other):
        return timedelta64(self._value * other, self.dtype._unit)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, timedelta64):
            return self._value / other._as_unit(self.dtype._unit)._value
        return timedelta64(self._value / other, self.dtype._unit)

    def __floordiv__(self, other):
        if isinstance(other, timedelta64):
            return self._value // other._as_unit(self.dtype._unit)._value
        return timedelta64(self._value // other, self.dtype._unit)

    def astype(self, dt, **kwargs):
        dt = dtype(dt)
        if dt.kind == 'm':
            return self._as_unit(dt._unit or 'D')
        return _cast_scalar(self, dt)


class datetime64(generic):
    kind = 'M'

    def __init__(self, value=0, unit='D'):
        if isinstance(value, datetime64):
            unit = value.dtype._unit or unit
            value = value._value
        elif isinstance(value, str):
            value, unit = _parse_datetime_string(value, unit)
        elif value is None:
            value = _NAT
        self.dtype = dtype('M8[%s]' % unit)
        self._value = int(value)

    def _pyvalue(self):
        return self._value

    def __int__(self):
        return int(self._value)

    def __index__(self):
        return int(self._value)

    def __hash__(self):
        return hash((self._value, self.dtype._unit))

    def __repr__(self):
        return 'numpy.datetime64(%r)' % self.__str__()

    def __str__(self):
        return _format_datetime(self._value, self.dtype._unit)

    def __bool__(self):
        return self._value != _NAT

    def _as_unit(self, unit):
        if unit is None or unit == self.dtype._unit:
            return self
        factor = _UNIT_AS[self.dtype._unit] / _UNIT_AS[unit]
        value = self._value * factor if factor < 1 else self._value // factor
        return datetime64(int(value), unit)

    def _cmp_value(self, other):
        if isinstance(other, datetime64):
            return other._as_unit(self.dtype._unit)._value
        if isinstance(other, str):
            return datetime64(other)._as_unit(self.dtype._unit)._value
        raise TypeError("Cannot compare datetime64 with %r" % type(other).__name__)

    def __eq__(self, other):
        try:
            return self._value == self._cmp_value(other)
        except Exception:
            return NotImplemented

    def __lt__(self, other):
        return self._value < self._cmp_value(other)

    def __le__(self, other):
        return self._value <= self._cmp_value(other)

    def __gt__(self, other):
        return self._value > self._cmp_value(other)

    def __ge__(self, other):
        return self._value >= self._cmp_value(other)

    def __add__(self, other):
        if isinstance(other, timedelta64):
            unit = other.dtype._unit
            base = self._as_unit(unit)
            return datetime64(base._value + other._value, unit)
        return NotImplemented

    __radd__ = __add__

    def __sub__(self, other):
        if isinstance(other, datetime64):
            unit = self.dtype._unit
            return timedelta64(self._value - other._as_unit(unit)._value, unit)
        if isinstance(other, timedelta64):
            unit = other.dtype._unit
            base = self._as_unit(unit)
            return datetime64(base._value - other._value, unit)
        return NotImplemented

    def astype(self, dt, **kwargs):
        dt = dtype(dt)
        if dt.kind == 'M':
            return self._as_unit(dt._unit)
        if dt.kind == 'm':
            return timedelta64(self._value, self.dtype._unit)
        return _cast_scalar(self, dt)


_CHAR_TO_TYPE_REV = {}
_CHAR_TO_TYPE = {}


def _install_scalar_types():
    pairs = {
        '?': bool_, 'b': int8, 'B': uint8, 'h': int16, 'H': uint16,
        'i': int32, 'I': uint32, 'l': int64, 'L': uint64,
        'e': float16, 'f': float32, 'd': float64, 'g': float64,
        'F': complex64, 'D': complex128, 'G': complex128,
        'S': bytes_, 'U': str_, 'O': object_, 'V': void,
        'M': datetime64, 'm': timedelta64,
    }
    _CHAR_TO_TYPE.update(pairs)
    _CHAR_TO_TYPE_REV.update({cls: char for char, cls in pairs.items()})
    for char, cls in pairs.items():
        _TYPE_TO_CHAR.setdefault(cls, char)
    for obj in list(dtype._cache.values()):
        obj.type = pairs.get(obj._char, object_)
        obj.base = obj


# ---------------------------------------------------------------------------
# scalar conversion helpers
# ---------------------------------------------------------------------------
def _cast_scalar(value, dt):
    dt = dtype(dt)
    if isinstance(value, generic):
        value = value._pyvalue()
    char = dt._char
    if char == '?':
        return bool_(value)
    if dt.kind == 'i' or dt.kind == 'u':
        return dt.type(value)
    if dt.kind == 'f':
        return dt.type(float(value))
    if dt.kind == 'c':
        return dt.type(complex(value))
    if char == 'S':
        if isinstance(value, str):
            value = value.encode()
        elif not isinstance(value, bytes):
            value = str(value).encode()
        return bytes_(value[:dt.itemsize] if dt.itemsize else value)
    if char == 'U':
        return str_(str(value)[:dt.itemsize // 4] if dt.itemsize else str(value))
    if char == 'V':
        return value if isinstance(value, void) else void(value)
    if char == 'M':
        if isinstance(value, datetime64):
            return value._as_unit(dt._unit)
        return datetime64(value, dt._unit or 'D')
    if char == 'm':
        if isinstance(value, timedelta64):
            return value._as_unit(dt._unit)
        return timedelta64(value, dt._unit or 'D')
    return value


def _encode_value(value, dt):
    """Best-effort ``tobytes()`` for a single scalar."""
    dt = dtype(dt)
    if isinstance(value, generic):
        value = value._pyvalue()
    try:
        if dt.kind == 'b':
            return bytes([1 if value else 0])
        if dt.kind == 'i':
            return int(value).to_bytes(dt.itemsize, 'little', signed=True)
        if dt.kind == 'u':
            return int(value).to_bytes(dt.itemsize, 'little', signed=False)
        if dt.kind == 'f':
            fmt = {2: 'e', 4: 'f', 8: 'd'}.get(dt.itemsize, 'd')
            return struct.pack('<' + fmt, float(value))
        if dt.kind == 'c':
            fmt = 'f' if dt.itemsize == 8 else 'd'
            return struct.pack('<' + fmt * 2, value.real, value.imag)
        if dt._char == 'S':
            return bytes(value).ljust(dt.itemsize, b'\0')
        if dt._char == 'U':
            return str(value).encode('utf-32-le').ljust(dt.itemsize, b'\0')
        if dt.kind in 'Mm':
            return int(value).to_bytes(8, 'little', signed=True)
        if dt.kind == 'V':
            if isinstance(value, tuple):
                return b''.join(_encode_value(v, f[0])
                                for v, f in zip(value, dt.fields.values()))
            return bytes(value).ljust(dt.itemsize, b'\0')[:dt.itemsize]
    except Exception:
        pass
    return b'\0' * dt.itemsize


_ISO_RE = re.compile(
    r'^(?P<y>-?\d{4})(?:-(?P<mo>\d{2})(?:-(?P<d>\d{2})'
    r'(?:[T ](?P<h>\d{2})(?::(?P<mi>\d{2})(?::(?P<s>\d{2})'
    r'(?:\.(?P<f>\d+))?)?)?)?)?)?$')


def _days_from_civil(y, m, d):
    y -= m <= 2
    era = (y if y >= 0 else y - 399) // 400
    yoe = y - era * 400
    doy = (153 * (m + (-3 if m > 2 else 9)) + 2) // 5 + d - 1
    doe = yoe * 365 + yoe // 4 - yoe // 100 + doy
    return era * 146097 + doe - 719468


def _civil_from_days(z):
    z += 719468
    era = (z if z >= 0 else z - 146096) // 146097
    doe = z - era * 146097
    yoe = (doe - doe // 1460 + doe // 36524 - doe // 146096) // 365
    y = yoe + era * 400
    doy = doe - (365 * yoe + yoe // 4 - yoe // 100)
    mp = (5 * doy + 2) // 153
    d = doy - (153 * mp + 2) // 5 + 1
    m = mp + (3 if mp < 10 else -9)
    return y + (m <= 2), m, d


def _parse_datetime_string(text, default_unit='D'):
    text = text.strip()
    if text.lower() in ('nat', 'none'):
        return _NAT, default_unit
    m = _ISO_RE.match(text)
    if not m:
        raise ValueError("Could not convert %r to datetime64" % (text,))
    g = m.groupdict()
    year = int(g['y'])
    month = int(g['mo'] or 1)
    day = int(g['d'] or 1)
    hour = int(g['h'] or 0)
    minute = int(g['mi'] or 0)
    second = int(g['s'] or 0)
    frac = g['f'] or ''
    if g['s'] is not None:
        unit = 's'
    elif g['mi'] is not None:
        unit = 'm'
    elif g['h'] is not None:
        unit = 'h'
    elif g['d'] is not None:
        unit = 'D'
    elif g['mo'] is not None:
        unit = 'M'
    else:
        unit = 'Y'
    if unit == 'Y':
        return year, 'Y'
    if unit == 'M':
        return year * 12 + month - 1, 'M'
    days = _days_from_civil(year, month, day)
    if unit == 'D':
        return days, 'D'
    total = days * 86400 + hour * 3600 + minute * 60 + second
    if frac:
        if len(frac) <= 6:
            return int(round(total * 10 ** 6 + int(frac.ljust(6, '0')))), 'us'
        return int(round(total * 10 ** 9 + int(frac.ljust(9, '0')[:9]))), 'ns'
    if unit == 'h':
        return total // 3600, 'h'
    if unit == 'm':
        return total // 60, 'm'
    return total, 's'


def _parse_timedelta_string(text):
    text = text.strip()
    if text.lower() in ('nat', 'none'):
        return _NAT
    m = re.match(r'^(-?\d+) ?([A-Za-z]+)$', text)
    if m:
        return int(m.group(1))
    return int(round(float(text)))


def _format_datetime(value, unit):
    if value == _NAT:
        return 'NaT'
    unit = unit or 'D'
    if unit == 'Y':
        return '%04d' % value
    if unit == 'M':
        return '%04d-%02d' % (value // 12, value % 12 + 1)
    if unit == 'W':
        return '%04d-%02d-%02d' % _civil_from_days(value * 7)
    if unit == 'D':
        return '%04d-%02d-%02d' % _civil_from_days(value)
    scale = {'h': 3600, 'm': 60, 's': 1, 'ms': 10 ** -3, 'us': 10 ** -6,
             'ns': 10 ** -9, 'ps': 10 ** -12, 'fs': 10 ** -15, 'as': 10 ** -18}
    seconds = value * scale[unit]
    days = int(math.floor(seconds / 86400))
    rem = seconds - days * 86400
    y, mo, d = _civil_from_days(days)
    h = int(rem // 3600)
    mi = int((rem % 3600) // 60)
    sec = rem - h * 3600 - mi * 60
    if unit == 'h':
        return '%04d-%02d-%02dT%02d' % (y, mo, d, h)
    if unit == 'm':
        return '%04d-%02d-%02dT%02d:%02d' % (y, mo, d, h, mi)
    if unit == 's':
        return '%04d-%02d-%02dT%02d:%02d:%02d' % (y, mo, d, h, mi, int(sec))
    digits = {'ms': 3, 'us': 6, 'ns': 9, 'ps': 12, 'fs': 15, 'as': 18}[unit]
    frac_int = int(round((sec - int(sec)) * 10 ** digits))
    return '%04d-%02d-%02dT%02d:%02d:%02d.%0*d' % (
        y, mo, d, h, mi, int(sec), digits, frac_int)


def _format_timedelta(value, unit):
    unit = unit or 'D'
    if value == _NAT:
        return 'NaT'
    sign = '-' if value < 0 else ''
    value = abs(value)
    scale = {'W': 604800, 'D': 86400, 'h': 3600, 'm': 60, 's': 1,
             'ms': 10 ** -3, 'us': 10 ** -6, 'ns': 10 ** -9,
             'ps': 10 ** -12, 'fs': 10 ** -15, 'as': 10 ** -18}
    seconds = value * scale[unit]
    days = int(seconds // 86400)
    rem = seconds - days * 86400
    h = int(rem // 3600)
    mi = int((rem % 3600) // 60)
    sec = rem - h * 3600 - mi * 60
    out = sign
    if days:
        out += '%d days ' % days
    if h or days:
        out += '%02d:' % h
    out += '%02d:%02d' % (mi, int(sec))
    frac = sec - int(sec)
    if frac > 0:
        text = ('%.9f' % frac)[2:].rstrip('0')
        if text:
            out += '.' + text
    return out


def _scalar_from(value, dt):
    """Convert a stored Python value into the matching NumPy scalar."""
    dt = dtype(dt)
    char = dt._char
    if char == 'O':
        return value
    if char == 'V':
        return value if isinstance(value, void) else void(value)
    if char == 'M':
        return datetime64(value, dt._unit or 'D')
    if char == 'm':
        return timedelta64(value, dt._unit or 'D')
    return _cast_scalar(value, dt)


def _py_value(value):
    if isinstance(value, generic):
        return value._pyvalue()
    return value


# ===========================================================================
# Section 3 -- ndarray
# ===========================================================================
_DT = dtype
builtin_type = type
builtin_object = object


def _c_strides(shape):
    strides = []
    acc = 1
    for n in reversed(shape):
        strides.append(acc)
        acc *= n
    return tuple(reversed(strides))


def _f_strides(shape):
    strides = []
    acc = 1
    for n in shape:
        strides.append(acc)
        acc *= n
    return tuple(strides)


def _idx_tuple(shape):
    if not shape:
        return [()]
    return itertools.product(*[range(n) for n in shape])


def _flatten_nested(obj):
    """Flatten nested sequences, returning ``(flat, shape)``."""
    if isinstance(obj, ndarray):
        return list(obj._values()), obj._shape
    if isinstance(obj, (bytes, bytearray, str, generic, complex, dict)) or \
            not isinstance(obj, _cabc.Iterable):
        return [obj], ()
    items = list(obj)
    if not items:
        return [], (0,)
    parts = [_flatten_nested(x) for x in items]
    shapes = {p[1] for p in parts}
    if len(shapes) == 1 and len(parts) > 0:
        shape = shapes.pop()
        flat = []
        for p in parts:
            flat.extend(p[0])
        return flat, (len(parts),) + shape
    flat = []
    for p in parts:
        flat.extend(p[0])
    return flat, (len(flat),)


class flagsobj(metaclass=_DocMeta):
    def __init__(self, arr):
        self._arr = arr

    _writeable_no_warn = True

    @property
    def owndata(self):
        return self._arr._base is None

    @property
    def writeable(self):
        return not getattr(self._arr, '_readonly', False)

    @writeable.setter
    def writeable(self, value):
        self._arr._readonly = not value

    @property
    def writebackifcopy(self):
        return False

    @property
    def aligned(self):
        return True

    @property
    def c_contiguous(self):
        return self._arr._is_c_contiguous()

    @property
    def f_contiguous(self):
        return self._arr._is_f_contiguous()

    @property
    def contiguous(self):
        return self.c_contiguous

    @property
    def carray(self):
        return self.c_contiguous

    @property
    def farray(self):
        return self.f_contiguous

    @property
    def forc(self):
        return self.f_contiguous

    @property
    def fnc(self):
        return not self.f_contiguous

    @property
    def forc_updateifcopy(self):
        return False

    _names = ('C_CONTIGUOUS', 'F_CONTIGUOUS', 'OWNDATA', 'WRITEABLE',
              'ALIGNED', 'WRITEBACKIFCOPY')

    def __getitem__(self, key):
        if isinstance(key, str):
            if key == 'C_CONTIGUOUS':
                return self.c_contiguous
            if key == 'F_CONTIGUOUS':
                return self.f_contiguous
            if key == 'OWNDATA':
                return self.owndata
            if key == 'WRITEABLE':
                return self.writeable
            if key == 'ALIGNED':
                return self.aligned
            if key == 'WRITEBACKIFCOPY':
                return self.writebackifcopy
            raise KeyError(key)
        if key in (0, 2, 4, 8, 16, 32):
            return {
                0: self.c_contiguous, 2: self.f_contiguous, 4: self.owndata,
                8: self.aligned, 16: self.writeable, 32: self.writebackifcopy,
            }[key]
        raise KeyError(key)

    def __repr__(self):
        return ('  C_CONTIGUOUS : %s\n  F_CONTIGUOUS : %s\n  OWNDATA : %s\n'
                '  WRITEABLE : %s\n  ALIGNED : %s\n'
                '  WRITEBACKIFCOPY : False' % (
                    self.c_contiguous, self.f_contiguous, self.owndata,
                    self.writeable, self.aligned))


class flatiter(metaclass=_DocMeta):
    def __init__(self, arr):
        self._base = arr
        self._pos = 0

    @property
    def base(self):
        return self._base

    @property
    def index(self):
        return self._pos

    @property
    def coords(self):
        return ()

    def copy(self):
        return flatiter(self._base.copy())

    def __array__(self, dtype=None, copy=None):
        return array(self)

    def __iter__(self):
        return self

    def __next__(self):
        if self._pos >= self.base.size:
            raise StopIteration
        item = self[self._pos]
        self._pos += 1
        return item

    def __len__(self):
        return self.base.size

    def __getitem__(self, key):
        arr = self.base.ravel()
        if isinstance(key, slice):
            return arr[key]
        n = arr.size
        key = operator.index(key)
        if key < 0:
            key += n
        if not (0 <= key < n):
            raise IndexError("index %d is out of bounds" % key)
        return _scalar_from(arr._flat[arr._offset + key], arr._dtype)

    def __setitem__(self, key, value):
        arr = self.base.ravel()
        n = arr.size
        if isinstance(key, slice):
            positions = list(range(*key.indices(n)))
            if isinstance(value, ndarray):
                vals = value._values()
            elif isinstance(value, (list, tuple)):
                vals = _flatten_nested(value)[0]
            else:
                vals = [value]
            for m, p in enumerate(positions):
                arr._flat[arr._offset + p] = _cast_value(vals[m % len(vals)],
                                                         arr._dtype)
            return
        key = operator.index(key)
        if key < 0:
            key += n
        if not (0 <= key < n):
            raise IndexError("index %d is out of bounds" % key)
        arr._flat[arr._offset + key] = _cast_value(value, arr._dtype)

    def __repr__(self):
        return '<numpy.flatiter object at %#x>' % id(self)


class ndarray(metaclass=_DocMeta):
    __array_priority__ = 0.0
    __hash__ = None

    def __new__(cls, shape, dtype=float64, buffer=None, offset=0,
                strides=None, order=None):
        obj = object.__new__(cls)
        obj._init_storage(shape, dtype, buffer, offset, strides, order)
        return obj

    def __init__(self, *args, **kwargs):
        # real ndarray does all its work in tp_new; subclasses such as
        # MaskedArray pass extra keywords here
        return None

    def _init_storage(self, shape, dtype=float64, buffer=None, offset=0,
                      strides=None, order=None):
        dt = _DT(dtype)
        if isinstance(shape, int):
            shape = (shape,)
        shape = tuple(int(s) for s in shape)
        self._shape = shape
        self._dtype = dt
        self._strides = _c_strides(shape)
        self._base = None
        self._readonly = False
        n = _prod(shape)
        if buffer is not None and hasattr(buffer, '_values'):
            flat = list(buffer._values())
        elif buffer is not None and isinstance(buffer, (bytes, bytearray)):
            flat = [_decode_value(buffer, i, dt) for i in range(n)]
        else:
            flat = [_zero_value(dt) for _ in range(n)]
        if len(flat) < n:
            flat = flat + [_zero_value(dt) for _ in range(n - len(flat))]
        self._flat = flat[:n] if n else []
        self._offset = int(offset)

    # -- construction helpers ----------------------------------------------
    @classmethod
    def _make(cls, flat, shape, dt, base=None, offset=0, strides=None):
        obj = object.__new__(cls)
        obj._flat = flat
        obj._shape = tuple(shape)
        obj._dtype = _DT(dt)
        obj._strides = _c_strides(obj._shape) if strides is None else tuple(strides)
        obj._offset = offset
        obj._base = base
        obj._readonly = False
        return obj

    def _like(self, flat, shape):
        return ndarray._make(flat, shape, self._dtype)

    # -- geometry -----------------------------------------------------------
    @property
    def shape(self):
        return self._shape

    @shape.setter
    def shape(self, value):
        self.resize(value)

    @property
    def dtype(self):
        return self._dtype

    @dtype.setter
    def dtype(self, value):
        new = self.astype(value)
        self._flat = new._flat
        self._dtype = new._dtype
        self._strides = new._strides
        self._shape = new._shape
        self._offset = 0

    @property
    def ndim(self):
        return len(self._shape)

    @property
    def size(self):
        return _prod(self._shape)

    @property
    def itemsize(self):
        return self._dtype.itemsize

    @property
    def nbytes(self):
        return self.size * self.itemsize

    @property
    def strides(self):
        return tuple(s * self.itemsize for s in self._strides)

    @property
    def base(self):
        return self._base

    @property
    def flags(self):
        return flagsobj(self)

    @property
    def flat(self):
        return flatiter(self)

    @property
    def data(self):
        return _buffer(self)

    __array_priority__ = 0.0

    def __array_finalize__(self, obj):
        return None

    def __array_prepare__(self, array, context=None):
        return array

    def __array_wrap__(self, array, context=None, return_scalar=False):
        return array

    @property
    def __array_interface__(self):
        return {
            'data': (id(self._flat) + self._offset * max(self.itemsize, 1), False),
            'shape': self._shape,
            'typestr': self._dtype.str,
            'strides': self.strides if not self._is_c_contiguous() else None,
            'descr': self._dtype.descr,
            'version': 3,
        }

    @property
    def __array_struct__(self):
        raise AttributeError("the pure-python shim has no PEP-3118 buffer")

    @property
    def T(self):
        return self.transpose()

    @property
    def real(self):
        if self._dtype.kind == 'c':
            return ndarray._make([complex(v).real for v in self._values()],
                                 self._shape, dtype('d'))
        return self

    @property
    def imag(self):
        if self._dtype.kind == 'c':
            return ndarray._make([complex(v).imag for v in self._values()],
                                 self._shape, dtype('d'))
        return zeros(self._shape, dtype=self._dtype)

    def conj(self):
        if self._dtype.kind == 'c':
            return ndarray._make([complex(v).conjugate() for v in self._values()],
                                 self._shape, self._dtype)
        return self.copy()

    conjugate = conj

    # -- internal -----------------------------------------------------------
    def _is_c_contiguous(self):
        return self._strides == _c_strides(self._shape)

    def _is_f_contiguous(self):
        return self._strides == _f_strides(self._shape)

    def _positions(self):
        if not self._shape:
            return [self._offset]
        out = []
        for idx in _idx_tuple(self._shape):
            pos = self._offset
            for i, s in zip(idx, self._strides):
                pos += i * s
            out.append(pos)
        return out

    def _values(self):
        flat = self._flat
        return [flat[p] for p in self._positions()]

    def _flat_positions(self):
        return self._positions()

    def _copy_internals_from(self, other):
        self._flat = other._flat
        self._shape = other._shape
        self._dtype = other._dtype
        self._strides = other._strides
        self._offset = other._offset
        self._base = other._base

    def _assign(self, value):
        """Broadcast ``value`` into every element of ``self``."""
        dt = self._dtype
        positions = self._positions()
        if isinstance(value, ndarray):
            vals = value._values()
            if len(vals) == 1:
                val = _cast_value(vals[0], dt)
                for p in positions:
                    self._flat[p] = val
            elif len(vals) == len(positions):
                for p, v in zip(positions, vals):
                    self._flat[p] = _cast_value(v, dt)
            else:
                bshape = value._shape
                if not _broadcast_shapes(self._shape, bshape) == self._shape:
                    raise ValueError(
                        "could not broadcast input array from shape %s into "
                        "shape %s" % (bshape, self._shape))
                bvals = _broadcast_values(value, self._shape)
                for p, v in zip(positions, bvals):
                    self._flat[p] = _cast_value(v, dt)
        elif isinstance(value, (list, tuple)):
            parts = [value]
            flat, shape = _flatten_nested(value)
            if shape == () and len(flat) == 1:
                val = _cast_value(flat[0], dt)
                for p in positions:
                    self._flat[p] = val
            elif len(flat) == len(positions):
                for p, v in zip(positions, flat):
                    self._flat[p] = _cast_value(v, dt)
            elif all(isinstance(x, (list, tuple, ndarray)) for x in value) and \
                    len(value) == len(positions):
                for p, v in zip(positions, value):
                    self._flat[p] = _cast_value(v, dt)
            else:
                raise ValueError("could not broadcast input array from shape "
                                 "%s into shape %s" % (shape, self._shape))
        else:
            val = _cast_value(value, dt)
            for p in positions:
                self._flat[p] = val

    # -- indexing -----------------------------------------------------------
    def _resolve_basic(self, key):
        """Return ``('scalar', pos)`` or ``('view', shape, strides, offset)``."""
        if not isinstance(key, tuple):
            key = (key,)
        orig_key = key
        n_ellipsis = sum(1 for k in key if k is Ellipsis)
        if n_ellipsis > 1:
            raise IndexError("an index can only have a single ellipsis")
        n_consumed = sum(1 for k in key
                         if k is not None and k is not Ellipsis)
        if n_ellipsis:
            fill = self.ndim - n_consumed
            newkey = []
            for k in key:
                if k is Ellipsis:
                    newkey.extend([slice(None)] * max(fill, 0))
                else:
                    newkey.append(k)
            key = tuple(newkey)
        elif n_consumed < self.ndim:
            key = key + (slice(None),) * (self.ndim - n_consumed)
        shape = self._shape
        strides = self._strides
        offset = self._offset
        newshape = []
        newstrides = []
        axis = 0
        for comp in key:
            if comp is None:
                newshape.append(1)
                newstrides.append(0)
                continue
            if axis >= self.ndim:
                raise IndexError("too many indices for array")
            n = shape[axis]
            stride = strides[axis]
            if isinstance(comp, slice):
                start, stop, step = comp.indices(n)
                length = max(0, (stop - start + (step - (1 if step > 0 else -1)))
                             // step)
                offset += start * stride
                newshape.append(length)
                newstrides.append(stride * step)
                axis += 1
            elif isinstance(comp, (int, generic)) or hasattr(comp, '__index__'):
                i = operator.index(comp)
                if i < 0:
                    i += n
                if not (0 <= i < n):
                    raise IndexError("index %d is out of bounds for axis %d "
                                     "with size %d" % (i, axis, n))
                offset += i * stride
                axis += 1
            else:
                return None
        while axis < self.ndim:
            newshape.append(shape[axis])
            newstrides.append(strides[axis])
            axis += 1
        if not newshape:
            if any(c is Ellipsis or isinstance(c, slice) for c in orig_key):
                # numpy hands back a 0-d view here (see ``np.cross``)
                return ('view', (), (), offset)
            return ('scalar', offset)
        return ('view', tuple(newshape), tuple(newstrides), offset)

    def __getitem__(self, key):
        if isinstance(key, str):
            return self._field(key)
        if isinstance(key, list) or (isinstance(key, ndarray) and
                                     key._dtype.kind != 'O' and
                                     key._dtype._char not in 'SU') or \
                (isinstance(key, tuple) and any(
                    isinstance(k, (list, ndarray)) for k in key)):
            return self._fancy_get(key)
        basic = self._resolve_basic(key)
        if basic is None:
            return self._fancy_get(key)
        if basic[0] == 'scalar':
            return _scalar_from(self._flat[basic[1]], self._dtype)
        _, shape, strides, offset = basic
        return ndarray._make(self._flat, shape, self._dtype, base=self,
                             offset=offset, strides=strides)

    def __setitem__(self, key, value):
        if isinstance(key, str):
            self._field(key)._assign(value)
            return
        if isinstance(key, list) or (isinstance(key, ndarray) and
                                     key._dtype._char not in 'SU' and
                                     key._dtype.kind != 'O') or \
                (isinstance(key, tuple) and any(
                    isinstance(k, (list, ndarray)) for k in key)):
            self._fancy_set(key, value)
            return
        basic = self._resolve_basic(key)
        if basic is None:
            self._fancy_set(key, value)
            return
        if basic[0] == 'scalar':
            self._flat[basic[1]] = _cast_value(value, self._dtype)
            return
        _, shape, strides, offset = basic
        view = ndarray._make(self._flat, shape, self._dtype, base=self,
                             offset=offset, strides=strides)
        view._assign(value)

    # -- structured dtypes --------------------------------------------------
    def _field(self, name):
        if self._dtype.fields is None:
            raise IndexError("only integers, slices (`:`), ellipsis (`...`), "
                             "numpy.newaxis (`None`) and integer or boolean "
                             "arrays are valid indices")
        fdt, off, _title = self._dtype.fields[name]
        if fdt.kind == 'O':
            flat = [v[list(self._dtype.names).index(name)]
                    if isinstance(v, tuple) else self._flat[p]
                    for p, v in zip(self._positions(), self._values())]
            return ndarray._make(flat, self._shape, fdt)
        flat = []
        for v in self._values():
            if isinstance(v, tuple):
                flat.append(v[list(self._dtype.names).index(name)])
            else:
                flat.append(0)
        return ndarray._make(flat, self._shape, fdt)

    def _fancy_get(self, key):
        comps = key if isinstance(key, tuple) else (key,)
        # locate the first fancy component and resolve the rest as slices
        fancy_pos = None
        for i, c in enumerate(comps):
            if isinstance(c, (list, ndarray)):
                fancy_pos = i
                break
        if fancy_pos is None:
            raise IndexError("unsupported index")
        fancy = comps[fancy_pos]
        if isinstance(fancy, ndarray) and fancy._dtype._char == '?':
            return self._mask_get(fancy)
        idx = _as_index_list(fancy)
        prefix_shape, prefix_strides, prefix_offsets = \
            self._leading_axes(comps[:fancy_pos])
        suffix = self._resolve_basic(comps[fancy_pos + 1:] + (Ellipsis,))
        if suffix is None:
            raise IndexError("unsupported index")
        tail = tuple(comps[fancy_pos + 1:])
        if tail and all(isinstance(c, (int, integer)) or
                        (isinstance(c, generic) and c.dtype.kind in 'iu')
                        for c in tail):
            # ``a[[0, 1], 1]`` -- the trailing integers pair with the fancy
            # index instead of slicing the remaining axes
            axis_len = self._shape[len(prefix_shape)]
            base_stride = self._strides[len(prefix_shape)]
            tail_off = 0
            for n, c in enumerate(tail):
                v = int(c)
                dim = self._shape[len(prefix_shape) + 1 + n]
                if v < 0:
                    v += dim
                if not (0 <= v < dim):
                    raise IndexError("index %d is out of bounds for axis %d"
                                     % (v, len(prefix_shape) + 1 + n))
                tail_off += v * self._strides[len(prefix_shape) + 1 + n]
            paired = []
            for poff in prefix_offsets:
                for i in idx:
                    if i < 0:
                        i += axis_len
                    if not (0 <= i < axis_len):
                        raise IndexError("index %d is out of bounds for "
                                         "axis %d with size %d"
                                         % (i, len(prefix_shape), axis_len))
                    paired.append(self._flat[poff + i * base_stride + tail_off])
            return ndarray._make(paired,
                                 tuple(prefix_shape) + (len(idx),),
                                 self._dtype)
        axis = len(prefix_shape)
        axis_len = self._shape[axis]
        stride = self._strides[axis]
        rest_shape = self._shape[axis + 1:]
        rest_strides = self._strides[axis + 1:]
        out_shape = tuple(prefix_shape) + (len(idx),) + tuple(rest_shape)
        out = []
        for poff in prefix_offsets:
            for i in idx:
                if i < 0:
                    i += axis_len
                if not (0 <= i < axis_len):
                    raise IndexError("index %d is out of bounds for axis %d "
                                     "with size %d"
                                     % (i, axis, axis_len))
                sub = ndarray._make(self._flat, rest_shape, self._dtype,
                                    offset=poff + i * stride,
                                    strides=rest_strides)
                out.extend(sub._values())
        return ndarray._make(out, out_shape, self._dtype)

    def _leading_axes(self, comps):
        """Resolve the plain axes before a fancy index into flat offsets."""
        if not comps:
            return (), (), [self._offset]
        res = self._resolve_basic(tuple(comps) + (Ellipsis,))
        if res is None:
            raise IndexError("unsupported index")
        if res[0] == 'scalar':
            return (), (), [res[1]]
        shape = tuple(res[1])[:len(comps)]
        strides = tuple(res[2])[:len(comps)]
        if not shape:
            return (), (), [res[3]]
        offsets = ndarray._make(self._flat, shape, self._dtype,
                                offset=res[3],
                                strides=strides)._positions()
        return shape, strides, offsets

    def _mask_get(self, mask):
        if mask._shape != self._shape:
            mask = broadcast_to(mask, self._shape)
        vals = self._values()
        mvals = mask._values()
        flat = [v for v, m in zip(vals, mvals) if m]
        return ndarray._make(flat, (len(flat),), self._dtype)

    def _fancy_set(self, key, value):
        comps = key if isinstance(key, tuple) else (key,)
        fancy_pos = None
        for i, c in enumerate(comps):
            if isinstance(c, (list, ndarray)):
                fancy_pos = i
                break
        if fancy_pos is None:
            raise IndexError("unsupported index")
        fancy = comps[fancy_pos]
        if isinstance(fancy, ndarray) and fancy._dtype._char == '?':
            mask = fancy
            if mask._shape != self._shape:
                mask = broadcast_to(mask, self._shape)
            positions = [p for p, m in zip(self._positions(), mask._values())
                         if m]
            target = ndarray._make(self._flat, (len(positions),), self._dtype)
            target._offset = positions[0] if positions else 0
            # write element-by-element through the base storage
            vals = value._values() if isinstance(value, ndarray) else None
            if vals is None:
                vals = _flatten_nested(value)[0] if isinstance(value, (list, tuple)) else [value]
            for n, p in enumerate(positions):
                v = vals[n % len(vals)] if vals else None
                self._flat[p] = _cast_value(v, self._dtype)
            return
        idx = _as_index_list(fancy)
        prefix = self._resolve_basic(comps[:fancy_pos])
        suffix = self._resolve_basic(comps[fancy_pos + 1:] + (Ellipsis,))
        if prefix is None or suffix is None:
            raise IndexError("unsupported index")
        if prefix[0] == 'scalar':
            prefix_offsets = [prefix[1]]
            prefix_shape = ()
        else:
            prefix_shape = prefix[1]
            prefix_offsets = ndarray._make(
                self._flat, prefix_shape, self._dtype, offset=prefix[3],
                strides=prefix[2])._positions()
        axis = len(prefix_shape)
        axis_len = self._shape[axis]
        stride = self._strides[axis]
        rest_shape = self._shape[axis + 1:]
        rest_strides = self._strides[axis + 1:]
        targets = []
        for poff in prefix_offsets:
            for i in idx:
                if i < 0:
                    i += axis_len
                if not (0 <= i < axis_len):
                    raise IndexError("index %d is out of bounds" % i)
                sub = ndarray._make(self._flat, rest_shape, self._dtype,
                                    offset=poff + i * stride,
                                    strides=rest_strides)
                targets.append(sub)
        if isinstance(value, ndarray):
            vals = value._values()
            if len(vals) == 1:
                vals = vals * len(targets)
        elif isinstance(value, (list, tuple)):
            vals = _flatten_nested(value)[0]
        else:
            vals = [value] * len(targets)
        for n, sub in enumerate(targets):
            v = vals[n]
            if rest_shape:
                if isinstance(v, (list, tuple)):
                    sub._assign(v)
                else:
                    sub._assign(v)
            else:
                self._flat[sub._offset] = _cast_value(v, self._dtype)

    # -- iteration / conversion --------------------------------------------
    def __len__(self):
        if not self._shape:
            raise TypeError("len() of unsized object")
        return self._shape[0]

    def __iter__(self):
        if not self._shape:
            raise TypeError("iteration over a 0-d array")
        n = self._shape[0]
        for i in range(n):
            yield self[i]

    def __contains__(self, item):
        return bool((self == item).any())

    def __bool__(self):
        if self.size != 1:
            raise ValueError("The truth value of an array with more than one "
                             "element is ambiguous. Use a.any() or a.all()")
        return bool(self._values()[0])

    def __float__(self):
        if self.size != 1:
            raise TypeError("only length-1 arrays can be converted to Python "
                            "scalars")
        return float(self._values()[0])

    def __int__(self):
        if self.size != 1:
            raise TypeError("only length-1 arrays can be converted to Python "
                            "scalars")
        return int(self._values()[0])

    def __index__(self):
        if self.size != 1 or self.ndim > 0:
            raise TypeError("only integer scalar arrays can be converted to a "
                            "scalar index")
        return operator.index(self._values()[0])

    def __complex__(self):
        return complex(self.__float__())

    def item(self, *args):
        if args:
            if len(args) == 1:
                return _scalar_from(self.ravel()._flat[self.ravel()._offset +
                                                       args[0]], self._dtype)
            flat = self[args[0]][args[1]] if len(args) == 2 else None
            return flat
        if self.size != 1:
            raise ValueError("can only convert an array of size 1 to a Python "
                             "scalar")
        return _scalar_from(self._values()[0], self._dtype).item() \
            if self._dtype._char not in 'V' else self._values()[0]

    def tolist(self):
        if not self._shape:
            return _py_value(self._values()[0])
        if self.ndim == 1:
            return [_py_value(v) for v in self._values()]
        return [self[i].tolist() for i in range(self._shape[0])]

    def tobytes(self, order='C'):
        dt = self._dtype
        out = b''.join(_encode_value(v, dt) for v in self._values())
        return out

    tostring = tobytes

    def __buffer__(self, flags=0):
        return memoryview(self.tobytes())

    def __repr__(self):
        return _array_repr(self, wrap=True)

    def __str__(self):
        return _array_repr(self, wrap=False)

    def __format__(self, spec):
        return str(self)

    # -- copies / views -----------------------------------------------------
    def copy(self, order='C'):
        return ndarray._make(self._values(), self._shape, self._dtype)

    def view(self, dtype=None, type=None):
        if type is None and isinstance(dtype, builtin_type) and \
                issubclass(dtype, ndarray):
            dtype, type = None, dtype
        if dtype is None:
            out = ndarray._make(self._flat, self._shape, self._dtype,
                                base=self._base if self._base is not None else self,
                                offset=self._offset,
                                strides=self._strides)
        else:
            out = ndarray._make(self._flat, self._shape, _DT(dtype),
                                base=self._base if self._base is not None else self,
                                offset=self._offset,
                                strides=self._strides)
        if type is not None and type is not ndarray:
            sub = builtin_object.__new__(type)
            sub.__dict__.update(out.__dict__)
            finalize = getattr(type, '__array_finalize__', None)
            if finalize is not None:
                try:
                    finalize(sub, self)
                except TypeError:
                    pass
            return sub
        return out

    def astype(self, dtype, order='K', casting='unsafe', subok=True,
               copy=True):
        dt = _DT(dtype)
        if dt == self._dtype and not copy:
            return self
        return ndarray._make([_cast_value(v, dt) for v in self._values()],
                             self._shape, dt)

    def partition(self, kth, axis=-1, kind='introselect', order=None):
        arr = partition(self, kth, axis=axis, kind=kind, order=order)
        self._assign(arr)

    def argpartition(self, kth, axis=-1, kind='introselect', order=None):
        return argpartition(self, kth, axis=axis, kind=kind, order=order)

    def tofile(self, fid, sep='', format='%s'):
        if sep:
            raise NotImplementedError("text mode tofile is not supported")
        data = self.tobytes()
        if hasattr(fid, 'write'):
            fid.write(data)
        else:
            with open(fid, 'wb') as fh:
                fh.write(data)

    def fill(self, value):
        self._assign(value)

    def resize(self, new_shape, refcheck=True):
        if isinstance(new_shape, int):
            new_shape = (new_shape,)
        new_shape = tuple(int(s) for s in new_shape)
        if -1 in new_shape:
            known = _prod([s for s in new_shape if s != -1])
            new_shape = tuple(self.size // known if s == -1 else s
                              for s in new_shape)
        n = _prod(new_shape)
        vals = self._values()
        if n > len(vals):
            vals = vals + [_zero_value(self._dtype) for _ in range(n - len(vals))]
        else:
            vals = vals[:n]
        self._flat = vals
        self._shape = new_shape
        self._strides = _c_strides(new_shape)
        self._offset = 0
        self._base = None

    def reshape(self, *shape, order='C'):
        if len(shape) == 1:
            only = shape[0]
            if isinstance(only, (tuple, list)):
                shape = tuple(only)
            elif isinstance(only, ndarray):
                shape = tuple(int(v) for v in only.ravel()._values())
            else:
                shape = (only,)
        shape = tuple(int(s) if not isinstance(s, generic) else int(s)
                      for s in shape)
        if -1 in shape:
            known = _prod([s for s in shape if s != -1])
            if known == 0:
                raise ValueError("cannot reshape array of size %d into shape %s"
                                 % (self.size, shape))
            shape = tuple(self.size // known if s == -1 else s for s in shape)
        if _prod(shape) != self.size:
            raise ValueError("cannot reshape array of size %d into shape %s"
                             % (self.size, shape))
        if self._is_c_contiguous():
            return ndarray._make(self._flat, shape, self._dtype,
                                 base=self._base, offset=self._offset)
        return ndarray._make(self._values(), shape, self._dtype)

    def ravel(self, order='C'):
        if self._is_c_contiguous():
            return ndarray._make(self._flat, (self.size,), self._dtype,
                                 base=self._base, offset=self._offset)
        return ndarray._make(self._values(), (self.size,), self._dtype)

    def flatten(self, order='C'):
        return ndarray._make(self._values(), (self.size,), self._dtype)

    def squeeze(self, axis=None):
        if axis is None:
            shape = tuple(s for s in self._shape if s != 1)
        else:
            axes = (axis,) if isinstance(axis, int) else tuple(axis)
            axes = tuple(_normalize_axis(a, self.ndim) for a in axes)
            shape = tuple(s for i, s in enumerate(self._shape)
                          if not (i in axes and s == 1))
        return self.reshape(shape)

    def swapaxes(self, axis1, axis2):
        return _swapaxes(self, axis1, axis2)

    def transpose(self, *axes):
        if not axes or axes == (None,):
            axes = tuple(range(self.ndim))[::-1]
        elif len(axes) == 1 and isinstance(axes[0], (tuple, list)):
            axes = tuple(axes[0])
        return _transpose(self, axes)

    def repeat(self, repeats, axis=None):
        if axis is None:
            items = self._values()
            if isinstance(repeats, int):
                out = []
                for v in items:
                    out.extend([v] * repeats)
                return ndarray._make(out, (len(out),), self._dtype)
            out = []
            for v, r in zip(items, repeats):
                out.extend([v] * int(r))
            return ndarray._make(out, (len(out),), self._dtype)
        axis = _normalize_axis(axis, self.ndim)
        pieces = []
        for i in range(self._shape[axis]):
            r = repeats if isinstance(repeats, int) else int(repeats[i])
            piece = take(self, [i], axis=axis)
            pieces.extend([piece] * r)
        return concatenate(pieces, axis=axis)

    def take(self, indices, axis=None, out=None, mode='raise'):
        return take(self, indices, axis=axis, out=out, mode=mode)

    def put(self, indices, values, mode='raise'):
        put(self, indices, values, mode=mode)

    # -- reductions ---------------------------------------------------------
    def _reduce(self, name, axis=None, dtype=None, out=None, keepdims=False,
                initial=_NO_VALUE, where=True):
        return _reduce(self, name, axis=axis, dtype=dtype, out=out,
                       keepdims=keepdims, initial=initial)

    def sum(self, axis=None, dtype=None, out=None, keepdims=False,
            initial=_NO_VALUE, where=True):
        return _reduce(self, 'add', axis=axis, dtype=dtype, out=out,
                       keepdims=keepdims, initial=initial)

    def prod(self, axis=None, dtype=None, out=None, keepdims=False,
             initial=_NO_VALUE, where=True):
        return _reduce(self, 'multiply', axis=axis, dtype=dtype, out=out,
                       keepdims=keepdims, initial=initial)

    def mean(self, axis=None, dtype=None, out=None, keepdims=False, where=True):
        return mean(self, axis=axis, dtype=dtype, out=out, keepdims=keepdims)

    def std(self, axis=None, dtype=None, out=None, ddof=0, keepdims=False,
            where=True):
        return std(self, axis=axis, dtype=dtype, out=out, ddof=ddof,
                   keepdims=keepdims)

    def var(self, axis=None, dtype=None, out=None, ddof=0, keepdims=False,
            where=True):
        return var(self, axis=axis, dtype=dtype, out=out, ddof=ddof,
                   keepdims=keepdims)

    def min(self, axis=None, out=None, keepdims=False, initial=_NO_VALUE,
            where=True):
        return _reduce(self, 'minimum', axis=axis, out=out,
                       keepdims=keepdims, initial=initial)

    def max(self, axis=None, out=None, keepdims=False, initial=_NO_VALUE,
            where=True):
        return _reduce(self, 'maximum', axis=axis, out=out,
                       keepdims=keepdims, initial=initial)

    def ptp(self, axis=None, out=None, keepdims=False):
        return self.max(axis=axis, keepdims=keepdims) - \
            self.min(axis=axis, keepdims=keepdims)

    def argmin(self, axis=None, out=None, keepdims=False):
        return _argminmax(self, axis, keepdims, want_max=False)

    def argmax(self, axis=None, out=None, keepdims=False):
        return _argminmax(self, axis, keepdims, want_max=True)

    def any(self, axis=None, out=None, keepdims=False, where=True):
        return _reduce_bool(self, axis, keepdims, all_=False)

    def all(self, axis=None, out=None, keepdims=False, where=True):
        return _reduce_bool(self, axis, keepdims, all_=True)

    def cumsum(self, axis=None, dtype=None, out=None):
        return cumsum(self, axis=axis, dtype=dtype, out=out)

    def cumprod(self, axis=None, dtype=None, out=None):
        return cumprod(self, axis=axis, dtype=dtype, out=out)

    def round(self, decimals=0, out=None):
        return round_(self, decimals=decimals, out=out)


    def clip(self, min=None, max=None, out=None, **kwargs):
        return clip(self, min, max, out=out)

    def nonzero(self):
        return nonzero(self)

    def sort(self, axis=-1, kind=None, order=None):
        srt = sort(self, axis=axis, kind=kind, order=order)
        self._flat = srt._flat
        self._shape = srt._shape
        self._strides = srt._strides
        self._offset = srt._offset
        self._base = None

    def argsort(self, axis=-1, kind=None, order=None):
        return argsort(self, axis=axis, kind=kind, order=order)

    def diagonal(self, offset=0, axis1=0, axis2=1):
        return diagonal(self, offset=offset, axis1=axis1, axis2=axis2)

    def trace(self, offset=0, axis1=0, axis2=1, dtype=None, out=None):
        return trace(self, offset=offset, axis1=axis1, axis2=axis2,
                     dtype=dtype, out=out)

    def searchsorted(self, v, side='left', sorter=None):
        return searchsorted(self, v, side=side, sorter=sorter)

    def dot(self, b, out=None):
        return dot(self, b, out=out)

    # -- arithmetic ---------------------------------------------------------
    def __add__(self, other):
        return _UFUNCS['add'](self, other)

    def __radd__(self, other):
        return _UFUNCS['add'](other, self)

    def __sub__(self, other):
        return _UFUNCS['subtract'](self, other)

    def __rsub__(self, other):
        return _UFUNCS['subtract'](other, self)

    def __mul__(self, other):
        return _UFUNCS['multiply'](self, other)

    def __rmul__(self, other):
        return _UFUNCS['multiply'](other, self)

    def __truediv__(self, other):
        return _UFUNCS['true_divide'](self, other)

    def __rtruediv__(self, other):
        return _UFUNCS['true_divide'](other, self)

    def __floordiv__(self, other):
        return _UFUNCS['floor_divide'](self, other)

    def __rfloordiv__(self, other):
        return _UFUNCS['floor_divide'](other, self)

    def __mod__(self, other):
        return _UFUNCS['remainder'](self, other)

    def __rmod__(self, other):
        return _UFUNCS['remainder'](other, self)

    def __divmod__(self, other):
        return (self // other, self % other)

    def __pow__(self, other):
        return _UFUNCS['power'](self, other)

    def __rpow__(self, other):
        return _UFUNCS['power'](other, self)

    def __matmul__(self, other):
        return matmul(self, other)

    def __rmatmul__(self, other):
        return matmul(other, self)

    def __and__(self, other):
        return _UFUNCS['bitwise_and'](self, other)

    __rand__ = __and__

    def __or__(self, other):
        return _UFUNCS['bitwise_or'](self, other)

    __ror__ = __or__

    def __xor__(self, other):
        return _UFUNCS['bitwise_xor'](self, other)

    __rxor__ = __xor__

    def __lshift__(self, other):
        return _UFUNCS['left_shift'](self, other)

    def __rshift__(self, other):
        return _UFUNCS['right_shift'](self, other)

    def __neg__(self):
        return _UFUNCS['negative'](self)

    def __pos__(self):
        return _UFUNCS['positive'](self)

    def __abs__(self):
        return _UFUNCS['absolute'](self)

    def __invert__(self):
        return _UFUNCS['invert'](self)

    def __eq__(self, other):
        return _UFUNCS['equal'](self, other)

    def __ne__(self, other):
        return _UFUNCS['not_equal'](self, other)

    def __lt__(self, other):
        return _UFUNCS['less'](self, other)

    def __le__(self, other):
        return _UFUNCS['less_equal'](self, other)

    def __gt__(self, other):
        return _UFUNCS['greater'](self, other)

    def __ge__(self, other):
        return _UFUNCS['greater_equal'](self, other)

    def __iadd__(self, other):
        self._assign(self + other)
        return self

    def __isub__(self, other):
        self._assign(self - other)
        return self

    def __imul__(self, other):
        self._assign(self * other)
        return self

    def __itruediv__(self, other):
        self._assign(self / other)
        return self

    def __ifloordiv__(self, other):
        self._assign(self // other)
        return self

    def __imod__(self, other):
        self._assign(self % other)
        return self

    def __ipow__(self, other):
        self._assign(self ** other)
        return self

    def __iand__(self, other):
        self._assign(self & other)
        return self

    def __ior__(self, other):
        self._assign(self | other)
        return self

    def __ixor__(self, other):
        self._assign(self ^ other)
        return self

    def __ilshift__(self, other):
        self._assign(self << other)
        return self

    def __irshift__(self, other):
        self._assign(self >> other)
        return self

    # -- pickle -------------------------------------------------------------
    def __reduce__(self):
        state = (1, self._shape, self._dtype, False, self.tobytes())
        return (_reconstruct, (ndarray, (0,), b'b'), state)

    def __setstate__(self, state):
        if isinstance(state, tuple) and len(state) == 5:
            _ver, shape, dt, fortran, data = state
            n = _prod(shape)
            dt = _DT(dt)
            flat = [_decode_value(data, i, dt) for i in range(n)]
            self._flat = flat
            self._shape = tuple(shape)
            self._dtype = dt
            self._strides = _c_strides(self._shape)
            self._offset = 0
            self._base = None
        elif isinstance(state, tuple) and len(state) == 2:
            self.__dict__.update(state[1])
        else:
            self.__dict__.update(state)

    def __deepcopy__(self, memo):
        new = self.copy()
        memo[id(self)] = new
        return new

    def __class_getitem__(cls, item):
        return types.GenericAlias(cls, item)


# ===========================================================================
# Section 4 -- scalar/array conversion, promotion, formatting
# ===========================================================================
def _zero_value(dt):
    dt = _DT(dt)
    char = dt._char
    if char == '?':
        return False
    if dt.kind in 'iulq':
        return 0
    if dt.kind == 'f':
        return 0.0
    if dt.kind == 'c':
        return 0j
    if char == 'S':
        return b''
    if char == 'U':
        return ''
    if char in 'Mm':
        return 0
    if char == 'V':
        return b'\0' * dt.itemsize
    return None


def _cast_value(value, dt):
    """Cast a single python value into the *storage* form of ``dt``."""
    dt = _DT(dt)
    if isinstance(value, ndarray):
        if value.size != 1:
            raise ValueError("setting an array element with a sequence")
        value = value._values()[0]
    if isinstance(value, generic):
        value = value._pyvalue()
    char = dt._char
    if char == '?':
        return bool(value)
    if dt.kind in 'iu':
        try:
            return _wrap_int(value, dt.itemsize * 8, dt.kind == 'u')
        except (TypeError, ValueError):
            return _wrap_int(float(value), dt.itemsize * 8, dt.kind == 'u')
    if dt.kind == 'f':
        if isinstance(value, complex):
            return float(value.real)
        return float(value)
    if dt.kind == 'c':
        return complex(value)
    if char == 'S':
        if isinstance(value, str):
            value = value.encode()
        elif not isinstance(value, bytes):
            value = str(value).encode()
        return value[:dt.itemsize] if dt.itemsize else value
    if char == 'U':
        text = str(value)
        return text[:dt.itemsize // 4] if dt.itemsize else text
    if char == 'V':
        if isinstance(value, tuple):
            return value
        return bytes(value)
    if char in 'Mm':
        if isinstance(value, str):
            conv = datetime64 if char == 'M' else timedelta64
            return int(conv(value)._pyvalue())
        if isinstance(value, (datetime64, timedelta64)):
            return int(value._pyvalue())
        return int(value)
    return value


def _cast_fn(dt):
    dt = _DT(dt)
    char = dt._char
    if char == '?':
        return bool
    if char == 'b':
        return lambda v: _wrap_int(v, 8, False)
    if char == 'B':
        return lambda v: _wrap_int(v, 8, True)
    if char == 'h':
        return lambda v: _wrap_int(v, 16, False)
    if char == 'H':
        return lambda v: _wrap_int(v, 16, True)
    if char == 'i':
        return lambda v: _wrap_int(v, 32, False)
    if char == 'I':
        return lambda v: _wrap_int(v, 32, True)
    if char == 'l':
        return lambda v: _wrap_int(v, 64, False)
    if char == 'L':
        return lambda v: _wrap_int(v, 64, True)
    if dt.kind == 'f':
        return float
    if dt.kind == 'c':
        return complex
    return lambda v: _cast_value(v, dt)


def _decode_value(data, index, dt):
    """Decode element ``index`` out of a raw byte string."""
    dt = _DT(dt)
    if dt.kind == 'V' and dt.fields:
        out = []
        for name in dt.names:
            fdt, off, _t = dt.fields[name]
            out.append(_decode_value(data[off:off + fdt.itemsize], 0, fdt))
        return tuple(out)
    chunk = data[index * dt.itemsize:(index + 1) * dt.itemsize]
    if dt.kind == 'b':
        return bool(chunk[0]) if chunk else False
    if dt.kind == 'i':
        return int.from_bytes(chunk, 'little', signed=True)
    if dt.kind == 'u':
        return int.from_bytes(chunk, 'little', signed=False)
    if dt.kind == 'f':
        fmt = {2: 'e', 4: 'f', 8: 'd'}.get(dt.itemsize, 'd')
        return struct.unpack('<' + fmt, chunk)[0]
    if dt.kind == 'c':
        fmt = 'f' if dt.itemsize == 8 else 'd'
        re_, im_ = struct.unpack('<' + fmt * 2, chunk)
        return complex(re_, im_)
    if dt._char == 'S':
        return chunk
    if dt._char == 'U':
        return chunk.decode('utf-32-le', 'ignore').rstrip('\0')
    if dt.kind in 'Mm':
        return int.from_bytes(chunk, 'little', signed=True)
    return chunk


class _buffer:
    """Very small stand-in for ``ndarray.data`` (a flat buffer view)."""

    def __init__(self, arr):
        self._arr = arr

    def tobytes(self):
        return self._arr.tobytes()

    def __len__(self):
        return self._arr.nbytes

    def __repr__(self):
        return '<numpy.ndarray data buffer of %d bytes>' % self._arr.nbytes


def _as_index_list(obj):
    if isinstance(obj, ndarray):
        return [operator.index(v) for v in obj._values()]
    return [operator.index(v) for v in obj]


def _broadcast_values(a, shape):
    """Materialise ``a`` (array or scalar) broadcast to ``shape``."""
    if not isinstance(a, ndarray):
        return [_py_value(a)] * int(_prod(shape))
    if a._shape != tuple(shape):
        a = broadcast_to(a, shape)
    return a._values()


def broadcast_to(a, shape, subok=False):
    a = asarray(a)
    shape = tuple(shape)
    padded = (1,) * (len(shape) - a.ndim) + a._shape
    pstrides = (0,) * (len(shape) - a.ndim) + a._strides
    for got, want in zip(padded, shape):
        if got != want and got != 1:
            raise ValueError("operands could not be broadcast together with "
                             "shapes %s %s" % (a._shape, shape))
    if a._shape == shape:
        return a.view()
    out = []
    for idx in _idx_tuple(shape):
        pos = a._offset
        for d, i in enumerate(idx):
            if padded[d] != 1:
                pos += i * pstrides[d]
        out.append(a._flat[pos])
    return ndarray._make(out, shape, a._dtype)


def broadcast_arrays(*args, subok=False):
    arrays = [asarray(a) for a in args]
    shape = _broadcast_shapes(*[a._shape for a in arrays])
    return [broadcast_to(a, shape) for a in arrays]


def _swapaxes(a, axis1, axis2):
    a = asarray(a)
    axis1 = _normalize_axis(axis1, a.ndim)
    axis2 = _normalize_axis(axis2, a.ndim)
    order = list(range(a.ndim))
    order[axis1], order[axis2] = order[axis2], order[axis1]
    return _transpose(a, order)


def _transpose(a, axes=None):
    a = asarray(a)
    if axes is None:
        axes = tuple(range(a.ndim))[::-1]
    axes = tuple(_normalize_axis(ax, a.ndim) for ax in axes)
    if len(axes) != a.ndim:
        raise ValueError("axes don't match array")
    shape = tuple(a._shape[ax] for ax in axes)
    strides = tuple(a._strides[ax] for ax in axes)
    return ndarray._make(a._flat, shape, a._dtype, base=a, offset=a._offset,
                         strides=strides)


# ---------------------------------------------------------------------------
# dtype promotion
# ---------------------------------------------------------------------------
_SAFE_ORDER = ['?', 'b', 'B', 'h', 'H', 'i', 'I', 'l', 'L', 'e', 'f', 'd',
               'F', 'D']


def _char_size(char):
    return _SIZE.get(char, 8) or 1


def _common_char(c1, c2):
    if c1 == c2:
        return c1
    k1 = _ABSTRACT.get(c1, 'O')
    k2 = _ABSTRACT.get(c2, 'O')
    if k1 == 'O' or k2 == 'O':
        return 'O'
    if c1 == '?' or c2 == '?':
        return c2 if c1 == '?' else c1
    if k1 in 'SU' or k2 in 'SU':
        if k1 == k2:
            return 'U' if ('U' in (k1, k2)) else 'S'
        return 'U'
    # complex / float / int
    order = {'i': 1, 'u': 1, 'f': 2, 'c': 3}
    if k1 == k2:
        size = max(_char_size(c1), _char_size(c2))
        return _char_for_size({'i': 'b', 'u': 'u', 'f': 'f', 'c': 'c'}[k1], size)
    o1, o2 = order[k1], order[k2]
    if o1 > o2:
        return _common_char(c2, c1)
    # o1 < o2 : promote the lower one upwards
    target = k2
    size = max(_char_size(c1), _char_size(c2))
    if target == 'f' and k1 in ('i', 'u'):
        size = max(size, 8 if _char_size(c1) >= 8 else 4)
        if k1 == 'u' and size < 8:
            size = 8
    if target == 'c':
        size = max(16, _char_size(c2)) if _char_size(c2) >= 16 else 16
        if k1 == 'f' and _char_size(c1) >= 8:
            size = 16
    try:
        return _char_for_size({'i': 'b', 'u': 'u', 'f': 'f', 'c': 'c'}[target],
                              size)
    except TypeError:
        return 'd'


def _dtype_of(x):
    if isinstance(x, dtype):
        return x
    if isinstance(x, ndarray):
        return x._dtype
    if isinstance(x, generic):
        return x.dtype
    if isinstance(x, type):
        return dtype(x)
    if isinstance(x, str):
        return dtype(x)
    if isinstance(x, bool):
        return dtype('?')
    if isinstance(x, int):
        return min_scalar_type(x)
    if isinstance(x, float):
        return dtype('d')
    if isinstance(x, complex):
        return dtype('D')
    if isinstance(x, bytes):
        return dtype('S%d' % max(len(x), 1))
    if isinstance(x, str):
        return dtype('U%d' % max(len(x), 1))
    return dtype('O')


def result_type(*arrays_and_dtypes):
    chars = []
    weak_int = None
    weak_float = None
    for x in arrays_and_dtypes:
        if isinstance(x, (bool, int, float, complex)) and not isinstance(x, generic):
            if isinstance(x, bool):
                chars.append('?')
            elif isinstance(x, int):
                weak_int = x if weak_int is None else max(weak_int, x)
            elif isinstance(x, float):
                weak_float = x
            else:
                chars.append('D')
            continue
        chars.append(_dtype_of(x)._char)
    if not chars:
        if weak_float is not None:
            return dtype('d')
        if weak_int is not None:
            return min_scalar_type(weak_int)
        return dtype('d')
    out = chars[0]
    for c in chars[1:]:
        out = _common_char(out, c)
    if weak_float is not None:
        if _ABSTRACT.get(out) == 'f' or _ABSTRACT.get(out) == 'c':
            pass
        elif _ABSTRACT.get(out) in ('i', 'u', 'b'):
            out = _common_char(out, 'd') if _char_size(out) >= 8 else 'f'
        else:
            out = _common_char(out, 'd')
    if weak_int is not None:
        if _ABSTRACT.get(out) in ('i', 'u', 'b'):
            needed = min_scalar_type(weak_int)._char
            out = _common_char(out, needed)
    return dtype(out)


def promote_types(type1, type2):
    return dtype(_common_char(_DT(type1)._char, _DT(type2)._char))


def min_scalar_type(a):
    if isinstance(a, ndarray):
        return dtype(a._dtype)
    if isinstance(a, generic):
        return dtype(a.dtype)
    if isinstance(a, bool):
        return dtype('?')
    if isinstance(a, int):
        for char, lo, hi in (('b', -128, 127), ('B', 0, 255),
                             ('h', -32768, 32767), ('H', 0, 65535),
                             ('i', -2 ** 31, 2 ** 31 - 1),
                             ('I', 0, 2 ** 32 - 1)):
            if lo <= a <= hi:
                return dtype(char)
        return dtype('L' if a >= 0 else 'l')
    if isinstance(a, float):
        return dtype('e') if abs(a) < 65504 else dtype('d')
    if isinstance(a, complex):
        return dtype('F')
    if isinstance(a, bytes):
        return dtype('S%d' % max(len(a), 1))
    if isinstance(a, str):
        return dtype('U%d' % max(len(a), 1))
    return dtype('O')


_SAFE_CASTS = {
    '?': set('?bBhHiIlLefdFD'),
    'b': set('bBhHiIlLefdFD'),
    'B': set('BhHiIlLefdFD'),
    'h': set('hHiIlLefdFD'),
    'H': set('HiIlLefdFD'),
    'i': set('iIlLefdFD'),
    'I': set('IlLefdFD'),
    'l': set('lefdFD'),
    'L': set('LefdFD'),
    'e': set('efdFD'),
    'f': set('fdFD'),
    'd': set('dFD'),
    'F': set('FD'),
    'D': set('D'),
}


def can_cast(from_, to, casting='safe'):
    src = _dtype_of(from_) if not isinstance(from_, (bool, int, float, complex)) \
        else min_scalar_type(from_)
    dst = _dtype_of(to)
    if casting in ('no', 'equiv'):
        if casting == 'no':
            return src.str == dst.str
        return src._char == dst._char
    if casting == 'unsafe':
        return True
    if src._char == dst._char:
        return True
    allowed = _SAFE_CASTS.get(src._char, set())
    if dst._char in allowed:
        if dst._char in 'SU':
            return False
        return True
    if casting == 'same_kind':
        sk = _ABSTRACT.get(src._char, 'O')
        dk = _ABSTRACT.get(dst._char, 'O')
        rank = {'b': 0, 'i': 1, 'u': 1, 'f': 2, 'c': 3}
        if sk in rank and dk in rank:
            if rank[dk] > rank[sk] or (rank[dk] == rank[sk] and
                                       _char_size(dst._char) >= _char_size(src._char)):
                return True
            if sk == dk:
                return True
            if sk == 'i' and dk == 'u':
                return False
    return False


# ---------------------------------------------------------------------------
# formatting
# ---------------------------------------------------------------------------
def _format_float(value):
    if value != value:
        return 'nan'
    if value in (float('inf'), float('-inf')):
        return 'inf' if value > 0 else '-inf'
    text = repr(float(value))
    return text


def _format_scalar_value(value, dt):
    char = dt._char if isinstance(dt, dtype) else dt
    if isinstance(value, (bool,)) or char == '?':
        return 'True' if value else 'False'
    if char in 'fc' or isinstance(value, (float, complex)):
        if isinstance(value, complex):
            if value.imag == 0:
                return _format_float(value.real) + '+0j'
            return '(' + _format_float(value.real) + '%+gj' % value.imag + ')'
        return _format_float(value)
    if char in 'SU':
        return repr(value if not isinstance(value, bytes) else value.decode('utf-8', 'replace'))
    if char == 'O':
        return repr(value)
    if char in 'Mm':
        return str(_scalar_from(value, dt))
    return str(value)


def _array_repr(a, wrap=True):
    prefix = 'array(' if wrap else ''
    col = len(prefix)
    body = _format_array_body(a, col)
    if not wrap:
        return body
    suffix = ''
    char = a._dtype._char
    if char not in '?lLdD':
        if char in 'SU':
            suffix = ', dtype=%r' % a._dtype.name
        elif char in 'Mm':
            suffix = ", dtype='%s'" % a._dtype.name
        else:
            suffix = ', dtype=%s' % a._dtype.name
    elif a._dtype._char == 'O':
        suffix = ', dtype=object'
    return prefix + body + suffix + ')'


def _format_array_body(a, col):
    dt = a._dtype
    if a.ndim == 0:
        return _format_scalar_value(a._values()[0], dt)
    if a.ndim == 1:
        items = [_format_scalar_value(v, dt) for v in a._values()]
        return '[' + ', '.join(items) + ']'
    rows = [_format_array_body(a[i], col + 1) for i in range(a._shape[0])]
    pad = ' ' * (col + 1)
    return '[' + (',\n' + pad).join(rows) + ']'


# ===========================================================================
# Section 5 -- ufunc class and instances
# ===========================================================================
class ufunc(metaclass=_DocMeta):
    """A pure-Python universal function."""

    # class-level placeholders (NumPy's C type exposes these as descriptors)
    nin = 2
    nout = 1
    nargs = 3
    ntypes = 0
    types = []
    identity = None
    signature = None

    def _get_strided_loop(self, *args, **kwargs):
        raise NotImplementedError("_get_strided_loop needs compiled loops")

    def _resolve_dtypes_and_context(self, *args, **kwargs):
        raise NotImplementedError("_resolve_dtypes_and_context needs compiled "
                                  "loops")

    def resolve_dtypes(self, *args, **kwargs):
        return None

    def __init__(self, name, nin, nout, func, out_kind='promote', identity=None,
                 doc=None):
        self.__name__ = name
        self.__doc__ = doc or ("%s pure-python ufunc" % name)
        self.nin = nin
        self.nout = nout
        self.nargs = nin + nout
        self._func = func
        self._out_kind = out_kind
        self.identity = identity
        self.types = []
        self.ntypes = 0
        self._resolve = None

    def __repr__(self):
        return "<ufunc '%s'>" % self.__name__

    def __str__(self):
        return self.__name__

    def _out_dtype(self, dtypes, dtype_arg=None):
        if dtype_arg is not None:
            return _DT(dtype_arg)
        kind = self._out_kind
        if kind == 'bool':
            return dtype('?')
        if kind == 'same':
            return dtypes[0] if dtypes else dtype('d')
        if kind == 'float':
            base = dtypes[0] if dtypes else dtype('d')
            if base.kind in 'fd':
                return base if base.kind == 'f' else dtype('d')
            if base.kind == 'c':
                return base
            return dtype('d')
        if kind == 'int':
            base = dtypes[0] if dtypes else dtype('l')
            if base.kind in 'iu':
                return base
            return dtype('l')
        if kind == 'complex':
            base = dtypes[0] if dtypes else dtype('D')
            if base.kind == 'c':
                return base
            return dtype('D')
        if kind == 'first':
            return dtypes[0] if dtypes else dtype('d')
        # promote
        if not dtypes:
            return dtype('d')
        out = dtypes[0]._char
        for d in dtypes[1:]:
            out = _common_char(out, d._char)
        return dtype(out)

    def _apply(self, values):
        return self._func(*values)

    def __call__(self, *args, **kwargs):
        out = kwargs.pop('out', None)
        dtype_arg = kwargs.pop('dtype', None)
        kwargs.pop('where', None)
        kwargs.pop('casting', None)
        kwargs.pop('order', None)
        kwargs.pop('subok', None)
        kwargs.pop('signature', None)
        kwargs.pop('extobj', None)
        if kwargs:
            raise TypeError("%s() got unexpected keyword argument %r"
                            % (self.__name__, next(iter(kwargs))))
        if len(args) < self.nin:
            raise TypeError("%s() takes exactly %d arguments (%d given)"
                            % (self.__name__, self.nin, len(args)))
        operands = [asarray(a) for a in args[:self.nin]]
        if self.nin == 1:
            shape = operands[0]._shape
        else:
            shape = _broadcast_shapes(*[o._shape for o in operands])
        dtypes = [o._dtype for o in operands]
        out_dt = self._out_dtype(dtypes, dtype_arg)
        if len(dtypes) == 1 and dtypes[0].kind == 'c' and \
                self.__name__ in ('absolute', 'fabs'):
            out_dt = _DT({8: 'f', 16: 'd', 32: 'g'}.get(dtypes[0].itemsize,
                                                       'd'))
        n = int(_prod(shape)) if shape else 1
        cast_out = _cast_fn(out_dt)
        if self.nin == 1:
            vals = _broadcast_values(operands[0], shape) if shape else \
                operands[0]._values()
            results = [[self._func(v)] for v in vals]
        else:
            cols = [_broadcast_values(o, shape) if shape else o._values()
                    for o in operands]
            if self.nout == 1:
                results = [[self._func(*vals)] for vals in zip(*cols)]
            else:
                results = [list(self._func(*vals)) for vals in zip(*cols)]
        outs = []
        for k in range(self.nout):
            flat = [cast_out(r[k]) for r in results]
            arr = ndarray._make(flat, shape, out_dt)
            outs.append(arr)
        if out is not None:
            targets = out if isinstance(out, tuple) else (out,)
            new_outs = []
            for arr, target in zip(outs, targets):
                if isinstance(target, ndarray):
                    target._assign(arr)
                    new_outs.append(target)
                else:
                    new_outs.append(arr)
            outs = new_outs
        if not shape and self.nout == 1:
            if isinstance(args[0], ndarray):
                return outs[0]
            return _scalar_from(outs[0]._values()[0], out_dt)
        return outs[0] if self.nout == 1 else tuple(outs)

    # -- methods ------------------------------------------------------------
    def reduce(self, array, axis=0, dtype=None, out=None, keepdims=False,
               initial=_NO_VALUE, where=True):
        return _reduce(array, self.__name__, axis=axis, dtype=dtype, out=out,
                       keepdims=keepdims, initial=initial)

    def accumulate(self, array, axis=0, dtype=None, out=None):
        return accumulate(array, axis=axis, dtype=dtype, ufunc=self)

    def outer(self, A, B, **kwargs):
        A = asarray(A).ravel()
        B = asarray(B).ravel()
        res = self(A[:, None], B[None, :])
        return res

    def at(self, a, indices, b=None):
        a = asarray(a)
        flat = a.ravel()
        for idx, target in zip(_as_index_list(indices), _as_sequence(b)):
            flat._flat[flat._offset + int(idx)] = _cast_value(target, a._dtype)

    def reduceat(self, array, indices, axis=0, dtype=None, out=None):
        arr = asarray(array)
        indices = _as_index_list(indices)
        out_vals = []
        for i, start in enumerate(indices):
            end = indices[i + 1] if i + 1 < len(indices) else len(arr)
            if start >= end:
                out_vals.append(arr[int(start)])
            else:
                out_vals.append(self.reduce(arr[int(start):int(end)]))
        return array(out_vals)


def _as_sequence(obj):
    if obj is None:
        return []
    if isinstance(obj, ndarray):
        return obj._values()
    if isinstance(obj, (list, tuple)):
        return list(obj)
    return [obj]


def _safe_div(a, b):
    try:
        return a / b
    except ZeroDivisionError:
        if isinstance(a, complex) or isinstance(b, complex):
            return complex(float('nan'), float('nan'))
        if a == 0:
            return float('nan')
        return math.copysign(float('inf'), a) * (1 if b >= 0 else -1)


def _safe_floor_div(a, b):
    if b == 0:
        return 0 if isinstance(a, int) else math.copysign(float('inf'), a)
    return a // b


def _safe_mod(a, b):
    if b == 0:
        return 0 if isinstance(a, int) else float('nan')
    return a % b


def _math1(real_fn, complex_fn=None):
    def wrapper(v):
        if isinstance(v, complex):
            if complex_fn is not None:
                return complex_fn(v)
            try:
                return real_fn(v)
            except (TypeError, ValueError, OverflowError):
                return complex(float('nan'), float('nan'))
        try:
            return real_fn(v)
        except (ValueError, OverflowError):
            return float('nan')
    return wrapper


def _cplx(fn):
    return lambda v: fn(complex(v))


def _unary(name, real_fn, complex_fn=None, out_kind='float', identity=None):
    uf = ufunc(name, 1, 1, _math1(real_fn, complex_fn), out_kind=out_kind,
               identity=identity)
    _UFUNCS[name] = uf
    return uf


def _binary(name, fn, out_kind='promote', identity=None):
    uf = ufunc(name, 2, 1, fn, out_kind=out_kind, identity=identity)
    _UFUNCS[name] = uf
    return uf


_UFUNCS = {}


def _install_ufuncs():
    add = _binary('add', operator.add, identity=0)
    _UFUNCS['divide'] = _binary('divide', _safe_div)
    true_divide = _UFUNCS['true_divide'] = _binary(
        'true_divide', _safe_div, out_kind='float')
    subtract = _binary('subtract', operator.sub)
    multiply = _binary('multiply', operator.mul, identity=1)
    floor_divide = _binary('floor_divide', _safe_floor_div)
    remainder = _binary('remainder', _safe_mod)
    _UFUNCS['mod'] = remainder
    fmod = _binary('fmod', _safe_mod)
    power = _binary('power', lambda a, b: a ** b)
    float_power = _binary('float_power', lambda a, b: float(a) ** float(b),
                          out_kind='float')
    negative = _unary('negative', operator.neg, out_kind='same')
    positive = _unary('positive', operator.pos, out_kind='same')
    def _absolute_value(v):
        return abs(v)

    absolute = _unary('absolute', _absolute_value, out_kind='same')
    fabs = _unary('fabs', abs, out_kind='float')
    sign = _unary('sign', lambda v: (0 if v == 0 else (1 if v > 0 else -1)),
                  lambda v: (0j if v == 0 else v / abs(v)), out_kind='same')
    sqrt = _unary('sqrt', math.sqrt, cmath.sqrt)
    square = _unary('square', lambda v: v * v, out_kind='same')
    cbrt = _unary('cbrt',
                  lambda v: math.copysign(abs(v) ** (1.0 / 3.0), v))
    reciprocal = _unary('reciprocal', lambda v: 1.0 / v,
                        lambda v: 1.0 / v, out_kind='float')
    rint = _unary('rint', lambda v: float(round(v)))
    floor = _unary('floor', lambda v: float(math.floor(v)))
    ceil = _unary('ceil', lambda v: float(math.ceil(v)))
    trunc = _unary('trunc', lambda v: float(math.trunc(v)))
    exp = _unary('exp', math.exp, cmath.exp)
    exp2 = _unary('exp2', lambda v: 2.0 ** v)
    expm1 = _unary('expm1', math.expm1)
    log = _unary('log', math.log, cmath.log)
    log2 = _unary('log2', math.log2)
    log10 = _unary('log10', math.log10, cmath.log10)
    log1p = _unary('log1p', math.log1p)
    sin = _unary('sin', math.sin, cmath.sin)
    cos = _unary('cos', math.cos, cmath.cos)
    tan = _unary('tan', math.tan, cmath.tan)
    arcsin = _unary('arcsin', math.asin, cmath.asin)
    arccos = _unary('arccos', math.acos, cmath.acos)
    arctan = _unary('arctan', math.atan, cmath.atan)
    sinh = _unary('sinh', math.sinh, cmath.sinh)
    cosh = _unary('cosh', math.cosh, cmath.cosh)
    tanh = _unary('tanh', math.tanh, cmath.tanh)
    arcsinh = _unary('arcsinh', math.asinh, cmath.asinh)
    arccosh = _unary('arccosh', math.acosh, cmath.acosh)
    arctanh = _unary('arctanh', math.atanh, cmath.atanh)
    _UFUNCS['degrees'] = _unary('degrees', math.degrees)
    _UFUNCS['rad2deg'] = _UFUNCS['degrees']
    _UFUNCS['radians'] = _unary('radians', math.radians)
    _UFUNCS['deg2rad'] = _UFUNCS['radians']
    isnan = _unary('isnan', lambda v: v != v, lambda v: False, out_kind='bool')
    isinf = _unary('isinf', lambda v: v in (float('inf'), float('-inf')),
                   lambda v: False, out_kind='bool')
    isfinite = _unary('isfinite',
                      lambda v: v not in (float('inf'), float('-inf')) and v == v,
                      lambda v: True, out_kind='bool')
    signbit = _unary('signbit', lambda v: math.copysign(1.0, v) < 0,
                     lambda v: False, out_kind='bool')
    isnat = _unary('isnat', lambda v: int(v) == _NAT, out_kind='bool')
    _UFUNCS['conj'] = _unary('conj', lambda v: v,
                             lambda v: complex(v).conjugate(),
                             out_kind='same')
    _UFUNCS['conjugate'] = _UFUNCS['conj']
    invert = _unary('invert', operator.invert, out_kind='same')
    _UFUNCS['logical_not'] = _unary('logical_not', lambda v: not v,
                                    out_kind='bool')
    logical_and = _binary('logical_and', lambda a, b: bool(a) and bool(b),
                          out_kind='bool')
    logical_or = _binary('logical_or', lambda a, b: bool(a) or bool(b),
                         out_kind='bool')
    logical_xor = _binary('logical_xor', lambda a, b: bool(a) != bool(b),
                          out_kind='bool')
    bitwise_and = _binary('bitwise_and', operator.and_)
    bitwise_or = _binary('bitwise_or', operator.or_)
    bitwise_xor = _binary('bitwise_xor', operator.xor)
    left_shift = _binary('left_shift', operator.lshift)
    right_shift = _binary('right_shift', operator.rshift)
    equal = _binary('equal', operator.eq, out_kind='bool')
    not_equal = _binary('not_equal', operator.ne, out_kind='bool')
    less = _binary('less', operator.lt, out_kind='bool')
    less_equal = _binary('less_equal', operator.le, out_kind='bool')
    greater = _binary('greater', operator.gt, out_kind='bool')
    greater_equal = _binary('greater_equal', operator.ge, out_kind='bool')
    maximum = _binary('maximum', lambda a, b: a if a >= b else b)
    minimum = _binary('minimum', lambda a, b: a if a <= b else b)
    fmax = _binary('fmax', lambda a, b: b if a != a else (a if a >= b else b))
    fmin = _binary('fmin', lambda a, b: b if a != a else (a if a <= b else b))
    hypot = _binary('hypot', math.hypot, out_kind='float')
    arctan2 = _binary('arctan2', math.atan2, out_kind='float')
    copysign = _binary('copysign', math.copysign, out_kind='float')
    nextafter = _binary('nextafter',
                        lambda a, b: b if a == b else math.nextafter(a, b),
                        out_kind='float')
    _UFUNCS['spacing'] = _unary('spacing', lambda v: math.ulp(v) if v == v else v)
    _UFUNCS['heaviside'] = _binary(
        'heaviside', lambda a, b: 1.0 if a > 0 else (0.0 if a < 0 else b),
        out_kind='float')
    gcd = _binary('gcd', math.gcd, out_kind='int')
    lcm = _binary('lcm', lambda a, b: abs(a * b) // math.gcd(a, b)
                  if a and b else 0, out_kind='int')
    _UFUNCS['logaddexp'] = _binary(
        'logaddexp', lambda a, b: math.log(math.exp(a) + math.exp(b)),
        out_kind='float')
    _UFUNCS['logaddexp2'] = _binary(
        'logaddexp2', lambda a, b: math.log2(2.0 ** a + 2.0 ** b),
        out_kind='float')

    def _ldexp(a, b):
        try:
            return math.ldexp(a, int(b))
        except OverflowError:
            return float('inf')

    _UFUNCS['ldexp'] = _binary('ldexp', _ldexp, out_kind='float')
    _UFUNCS['frexp'] = ufunc('frexp', 1, 2,
                             lambda v: math.frexp(v), out_kind='float')
    _UFUNCS['modf'] = ufunc('modf', 1, 2,
                            lambda v: (math.modf(v)[1], math.modf(v)[0]),
                            out_kind='float')
    _UFUNCS['divmod'] = ufunc('divmod', 2, 2, lambda a, b: divmod(a, b))
    _UFUNCS['divmod']._out_kind = 'promote'


def __getattr__(name):
    if name in _UFUNCS:
        return _UFUNCS[name]
    raise AttributeError("module %r has no attribute %r" % (__name__, name))


# ---------------------------------------------------------------------------
# reductions
# ---------------------------------------------------------------------------
def _axis_rows(a, axis):
    """Return ``(outer_shape, n, get_row)`` for a reduction along ``axis``."""
    a = asarray(a)
    axis = _normalize_axis(axis, a.ndim)
    outer = a._shape[:axis] + a._shape[axis + 1:]
    n = a._shape[axis]
    stride = a._strides[axis]
    rows = []
    outer_strides = a._strides[:axis] + a._strides[axis + 1:]
    base_positions = ndarray._make(
        a._flat, outer, a._dtype, offset=a._offset,
        strides=outer_strides)._positions()
    for pos in base_positions:
        rows.append([a._flat[pos + k * stride] for k in range(n)])
    return outer, n, rows


def _reduce(a, name, axis=None, dtype=None, out=None, keepdims=False,
            initial=_NO_VALUE):
    a = asarray(a)
    if isinstance(axis, (tuple, list)):
        axes = [int(x) for x in axis]
        if not axes:
            result = a.copy()
            if out is not None:
                out._assign(result)
                return out
            return result
        cur = a
        for ax in sorted((x + a.ndim if x < 0 else x for x in axes),
                         reverse=True):
            cur = _reduce(cur, name, axis=ax, dtype=dtype,
                          initial=initial)
        if keepdims:
            shape = list(a._shape)
            for ax in axes:
                shape[ax + a.ndim if ax < 0 else ax] = 1
            cur = cur.reshape(tuple(shape))
        if out is not None:
            out._assign(cur)
            return out
        return cur
    uf = _UFUNCS[name]
    op = uf._func
    if dtype is not None:
        red_dt = _DT(dtype)
    elif name in ('add', 'multiply') and a._dtype.kind in '?bB':
        red_dt = _DT('l')
    elif name in ('add', 'multiply') and a._dtype.kind in 'iu' and \
            a._dtype.itemsize < 8:
        red_dt = _DT('l' if a._dtype.kind == 'i' else 'L')
    else:
        red_dt = a._dtype
    cast = _cast_fn(red_dt)

    def do(vals):
        if not vals:
            if initial is not _NO_VALUE:
                return cast(initial)
            if uf.identity is not None:
                return cast(uf.identity)
            if name in ('minimum', 'maximum', 'fmax', 'fmin'):
                raise ValueError("zero-size array to reduction operation %s "
                                 "which has no identity" % name)
            return cast(0)
        if initial is not _NO_VALUE:
            acc = op(cast(initial), vals[0])
            start = 1
        else:
            acc = cast(vals[0])
            start = 1
        for v in vals[start:]:
            acc = op(acc, v)
        return cast(acc)

    if isinstance(axis, int) and axis < 0:
        axis += a.ndim
    if axis is None:
        result = do(a._values())
        if keepdims:
            return ndarray._make([result], (1,) * a.ndim, red_dt)
        if out is not None:
            out._assign(result)
            return out
        return _scalar_from(result, red_dt)
    outer, n, rows = _axis_rows(a, axis)
    flat = [do(row) for row in rows]
    shape = outer if not keepdims else a._shape[:axis] + (1,) + a._shape[axis + 1:]
    if keepdims:
        result = ndarray._make(flat, outer, red_dt)
        result = result.reshape(shape)
    else:
        result = ndarray._make(flat, outer, red_dt)
    if out is not None:
        out._assign(result)
        return out
    return result


def _argminmax(a, axis, keepdims, want_max):
    a = asarray(a)
    if axis is None:
        vals = a._values()
        if not vals:
            raise ValueError("attempt to get argmax of an empty sequence")
        best = 0
        for i, v in enumerate(vals):
            if (v > vals[best]) if want_max else (v < vals[best]):
                best = i
        if keepdims:
            return ndarray._make([best], (1,) * a.ndim, _DT('l'))
        return _scalar_from(best, _DT('l'))
    outer, n, rows = _axis_rows(a, axis)
    flat = []
    for row in rows:
        if not row:
            raise ValueError("attempt to get argmax of an empty sequence")
        best = 0
        for i, v in enumerate(row):
            if (v > row[best]) if want_max else (v < row[best]):
                best = i
        flat.append(best)
    result = ndarray._make(flat, outer, _DT('l'))
    if keepdims:
        result = result.reshape(a._shape[:axis] + (1,) + a._shape[axis + 1:])
    return result


def _reduce_bool(a, axis, keepdims, all_):
    a = asarray(a)
    fn = (lambda vals: all(bool(v) for v in vals)) if all_ else \
        (lambda vals: any(bool(v) for v in vals))
    if axis is None:
        res = fn(a._values())
        if keepdims:
            return ndarray._make([res], (1,) * a.ndim, _DT('?'))
        return bool_(res)
    outer, n, rows = _axis_rows(a, axis)
    flat = [fn(row) for row in rows]
    result = ndarray._make(flat, outer, _DT('?'))
    if keepdims:
        result = result.reshape(a._shape[:axis] + (1,) + a._shape[axis + 1:])
    return result


def accumulate(a, axis=0, dtype=None, ufunc=None):
    a = asarray(a)
    uf = ufunc or _UFUNCS['add']
    op = uf._func
    red_dt = _DT(dtype) if dtype is not None else a._dtype
    cast = _cast_fn(red_dt)
    if axis is None:
        vals = a._values()
        out = []
        acc = None
        for v in vals:
            acc = v if acc is None else op(acc, v)
            out.append(cast(acc))
        return ndarray._make(out, (len(out),), red_dt)
    outer, n, rows = _axis_rows(a, axis)
    out_rows = []
    for row in rows:
        acc = None
        row_out = []
        for v in row:
            acc = v if acc is None else op(acc, v)
            row_out.append(cast(acc))
        out_rows.append(row_out)
    flat = [v for row in out_rows for v in row]
    result = ndarray._make(flat, outer + (n,), red_dt)
    order = list(range(a.ndim))
    order.append(order.pop(axis))
    return _transpose(result, order)


# ===========================================================================
# Section 6 -- multiarray functions
# ===========================================================================
newaxis = None
Inf = inf = float('inf')
Infinity = PINF = inf
NINF = float('-inf')
NaN = nan = NAN = float('nan')
PZERO = 0.0
NZERO = -0.0
e = math.e
pi = math.pi
euler_gamma = 0.5772156649015329

#: error-state constants (``np.seterr`` / ``np.errstate``)
ERR_IGNORE = 0
ERR_WARN = 1
ERR_RAISE = 2
ERR_CALL = 3
ERR_PRINT = 4
ERR_LOG = 5
ERR_DEFAULT = 521
FPE_DIVIDEBYZERO = 1
FPE_OVERFLOW = 2
FPE_UNDERFLOW = 4
FPE_INVALID = 8
FPE_DEFAULT = 521
SHIFT_DIVIDEBYZERO = 0
SHIFT_OVERFLOW = 3
SHIFT_UNDERFLOW = 6
SHIFT_INVALID = 9
UFUNC_BUFSIZE_DEFAULT = 8192
UFUNC_PYVALS_NAME = 'UFUNC_PYVALS'
FLOATING_POINT_SUPPORT = 1
ALLOW_THREADS = 1
BUFSIZE = 8192
CLIP = 0
WRAP = 1
RAISE = 2
MAXDIMS = 64
MAY_SHARE_BOUNDS = 0
MAY_SHARE_EXACT = -1
_UFUNC_API = [None]
_ARRAY_API = [None]
LIST_PICKLE = 0
ITEM_HASOBJECT = 1
LIST_PICKLE = 0
ITEM_IS_POINTER = 2
NEEDS_INIT = 8
NEEDS_PYAPI = 16
USE_GETITEM = 0
USE_SETITEM = 1
DATETIMEUNITS = frozenset(['Y', 'M', 'W', 'D', 'h', 'm', 's', 'ms', 'us',
                           'ns', 'ps', 'fs', 'as'])
tracemalloc_domain = 389047
__cpu_features__ = {'SSE': True, 'SSE2': True, 'SSE3': False, 'SSSE3': False,
                    'SSE41': False, 'POPCNT': True, 'SSE42': False,
                    'AVX': False, 'F16C': False, 'XOP': False, 'FMA4': False,
                    'FMA3': False, 'AVX2': False, 'AVX512F': False}
__cpu_baseline__ = ['SSE', 'SSE2']
__cpu_dispatch__ = []
_UFUNCS_NAMES = ()


def _infer_dtype(values):
    """Infer the dtype NumPy would pick for a flat list of python values."""
    if not values:
        return dtype('d')
    has_complex = has_float = has_int = has_bool = has_str = has_bytes = False
    has_dt = has_td = has_obj = False
    max_str = max_bytes = 0
    for v in values:
        if isinstance(v, ndarray):
            return _common_char(v._dtype._char, _infer_dtype(v._values())._char)
        if isinstance(v, bool):
            has_bool = True
        elif isinstance(v, int):
            has_int = True
        elif isinstance(v, float):
            has_float = True
        elif isinstance(v, complex):
            has_complex = True
        elif isinstance(v, str):
            has_str = True
            max_str = max(max_str, len(v))
        elif isinstance(v, bytes):
            has_bytes = True
            max_bytes = max(max_bytes, len(v))
        elif isinstance(v, datetime64):
            has_dt = True
        elif isinstance(v, timedelta64):
            has_td = True
        elif isinstance(v, generic):
            dtv = v.dtype
            if dtv.kind in 'iufcb':
                return dtv
            has_obj = True
        elif v is None:
            has_obj = True
        else:
            has_obj = True
    if has_obj:
        return dtype('O')
    if has_complex:
        return dtype('D')
    if has_float:
        return dtype('d')
    if has_dt:
        return dtype('M8[D]')
    if has_td:
        return dtype('m8[D]')
    if has_str:
        return dtype('U%d' % max(max_str, 1))
    if has_bytes:
        return dtype('S%d' % max(max_bytes, 1))
    if has_int:
        return dtype('l')
    if has_bool:
        return dtype('?')
    return dtype('O')


def array(obj, dtype=None, copy=True, order='K', subok=False, ndmin=0,
          like=None):
    if isinstance(obj, ndarray):
        if dtype is None and not copy and not ndmin:
            return obj
        dt = _DT(dtype) if dtype is not None else obj._dtype
        out = obj.copy().astype(dt) if (copy or dt != obj._dtype) else obj
        if dtype is not None and dt == obj._dtype and copy:
            out = obj.copy()
        if out._shape != obj._shape:
            out = out.reshape(obj._shape)
    else:
        if isinstance(obj, (bytes, str)) and dtype is None:
            flat, shape = [obj], ()
        elif isinstance(obj, generic) and obj.dtype._char in 'SU':
            flat, shape = [obj._pyvalue()], ()
        else:
            _probe = _DT(dtype) if dtype is not None else None
            if (_probe is not None and _probe.kind == 'V' and _probe.fields
                    and isinstance(obj, (list, tuple)) and obj
                    and all(isinstance(x, (tuple, list)) for x in obj)):
                # a structured record list must not be flattened further
                flat, shape = list(obj), (len(obj),)
            else:
                flat, shape = _flatten_nested(obj)
        if dtype is not None:
            dt = _DT(dtype)
        elif shape == () and len(flat) == 1 and isinstance(
                flat[0], (datetime64, timedelta64)):
            dt = flat[0].dtype
        else:
            dt = _infer_dtype(flat)
        if dt.kind == 'V' and dt.fields:
            cast_flat = [tuple(_cast_value(x, fd[0])
                               for x, fd in zip(v, list(dt.fields.values())))
                         if isinstance(v, (tuple, list)) else _cast_value(v, dt)
                         for v in flat]
        elif dt._char == 'S' and shape == () and isinstance(flat[0], str):
            cast_flat = [_cast_value(flat[0].encode(), dt)]
        else:
            conv = _cast_fn(dt)
            cast_flat = []
            for v in flat:
                if isinstance(v, (datetime64, timedelta64)) and dt.kind not in 'Mm':
                    v = v._pyvalue()
                cast_flat.append(_cast_value(v, dt))
        out = ndarray._make(cast_flat, shape, dt)
    if ndmin and out.ndim < ndmin:
        out = out.reshape((1,) * (ndmin - out.ndim) + out._shape)
    return out


def asarray(a, dtype=None, order=None, like=None):
    if isinstance(a, ndarray):
        if dtype is None or _DT(dtype) == a._dtype:
            return a
        return a.astype(dtype)
    return array(a, dtype=dtype, copy=False)


def asanyarray(a, dtype=None, order=None, like=None):
    return asarray(a, dtype=dtype, order=order)


def ascontiguousarray(a, dtype=None, like=None):
    out = asarray(a, dtype=dtype)
    return out if out._is_c_contiguous() else out.copy()


def asfortranarray(a, dtype=None, like=None):
    out = asarray(a, dtype=dtype)
    return _transpose(_transpose(out), tuple(range(out.ndim - 1, -1, -1)))


def require(a, dtype=None, requirements=None, like=None):
    return asarray(a, dtype=dtype)


def copy(a, order='K', subok=False):
    return asarray(a).copy()


def empty(shape, dtype=float64, order='C', like=None):
    return zeros(shape, dtype=dtype)


def zeros(shape, dtype=float64, order='C', like=None):
    if isinstance(shape, int):
        shape = (shape,)
    else:
        shape = tuple(shape)
    dt = _DT(dtype)
    n = int(_prod(shape))
    return ndarray._make([_zero_value(dt) for _ in range(n)], shape, dt)


def ones(shape, dtype=float64, order='C', like=None):
    if isinstance(shape, int):
        shape = (shape,)
    else:
        shape = tuple(shape)
    dt = _DT(dtype)
    n = int(_prod(shape))
    one = _cast_value(1, dt)
    return ndarray._make([one] * n, shape, dt)


def full(shape, fill_value, dtype=None, order='C', like=None):
    if isinstance(shape, int):
        shape = (shape,)
    else:
        shape = tuple(shape)
    dt = _DT(dtype) if dtype is not None else _infer_dtype(
        list(_flatten_nested(fill_value)[0]))
    n = int(_prod(shape))
    val = _cast_value(fill_value, dt)
    return ndarray._make([val] * n, shape, dt)


def empty_like(prototype, dtype=None, order='K', subok=True, shape=None):
    p = asarray(prototype)
    return zeros(p._shape if shape is None else shape,
                 dtype=p._dtype if dtype is None else dtype)


def zeros_like(a, dtype=None, order='K', subok=True, shape=None):
    p = asarray(a)
    return zeros(p._shape if shape is None else shape,
                 dtype=p._dtype if dtype is None else dtype)


def ones_like(a, dtype=None, order='K', subok=True, shape=None):
    p = asarray(a)
    return ones(p._shape if shape is None else shape,
                dtype=p._dtype if dtype is None else dtype)


def full_like(a, fill_value, dtype=None, order='K', subok=True, shape=None):
    p = asarray(a)
    return full(p._shape if shape is None else shape, fill_value,
                dtype=p._dtype if dtype is None else dtype)


def arange(start, stop=None, step=1, dtype=None, like=None):
    if stop is None:
        start, stop = 0, start
    if step == 0:
        raise ZeroDivisionError("division by zero")
    if dtype is None:
        dt = _infer_dtype([start, stop, step])
        if dt.kind in 'iuf' and isinstance(start, int) and isinstance(stop, int) \
                and isinstance(step, int):
            dt = _DT('l')
        elif dt.kind == 'b':
            dt = _DT('l')
    else:
        dt = _DT(dtype)
    values = []
    cur = start
    if isinstance(cur, (datetime64, timedelta64)):
        while (cur < stop) if step > 0 else (cur > stop):
            values.append(cur._pyvalue())
            cur = cur + step
        return ndarray._make([_cast_value(v, dt) for v in values],
                             (len(values),), dt)
    step = step if not isinstance(step, generic) else step._pyvalue()
    start = start if not isinstance(start, generic) else start._pyvalue()
    stop = stop if not isinstance(stop, generic) else stop._pyvalue()
    if step > 0:
        n = max(0, int(math.ceil((stop - start) / step)))
    else:
        n = max(0, int(math.ceil((stop - start) / step)))
    conv = _cast_fn(dt)
    for i in range(n):
        values.append(conv(start + i * step))
    return ndarray._make(values, (len(values),), dt)


def linspace(start, stop, num=50, endpoint=True, retstep=False, dtype=None,
             axis=0):
    if num < 0:
        raise ValueError("Number of samples, %s, must be non-negative." % num)
    div = (num - 1) if endpoint else num
    if isinstance(start, ndarray) or isinstance(stop, ndarray):
        s = asarray(start)
        e = asarray(stop)
        dt = _DT(dtype) if dtype is not None else _common_char(
            _common_char(s._dtype._char, e._dtype._char), 'd')
        outs = []
        for i in range(num):
            t = 0.0 if div <= 0 else float(i) / div
            outs.append(s + (e - s) * t if endpoint or i < num else s)
        delta = (e - s) / div if div > 0 else nan
        stack = concatenate([o.reshape((1,) + o._shape) for o in outs], axis=0)
        return (stack, delta) if retstep else stack
    dt = _DT(dtype) if dtype is not None else dtype('d')
    if div <= 0:
        vals = [start] * num
    else:
        step = (stop - start) / div
        vals = [start + i * step for i in range(num)]
        if endpoint:
            vals[-1] = stop
    out = ndarray._make([_cast_value(v, dt) for v in vals], (num,), dt)
    if retstep:
        return out, (stop - start) / div
    return out


def identity(n, dtype=None):
    dt = _DT(dtype) if dtype is not None else dtype('d')
    out = zeros((n, n), dtype=dt)
    for i in range(n):
        out[i, i] = 1
    return out


def fromiter(iterable, dtype, count=-1, like=None):
    dt = _DT(dtype)
    conv = _cast_fn(dt)
    vals = []
    for v in iterable:
        vals.append(conv(v))
        if count >= 0 and len(vals) >= count:
            break
    return ndarray._make(vals, (len(vals),), dt)


def frombuffer(buffer, dtype=float64, count=-1, offset=0, like=None):
    dt = _DT(dtype)
    n = count if count >= 0 else (len(buffer) - offset) // dt.itemsize
    data = bytes(buffer)[offset:offset + n * dt.itemsize]
    return ndarray._make([_decode_value(data, i, dt) for i in range(n)],
                         (n,), dt)


def fromstring(string, dtype=float64, count=-1, sep='', like=None):
    dt = _DT(dtype)
    if sep == '':
        return frombuffer(string.encode() if isinstance(string, str) else string,
                          dtype=dt, count=count)
    parts = string.split(sep)
    if count >= 0:
        parts = parts[:count]
    return ndarray._make([_cast_value(x, dt) for x in parts], (len(parts),), dt)


def fromfile(file, dtype=float64, count=-1, sep='', offset=0, like=None):
    data = file.read() if hasattr(file, 'read') else open(file, 'rb').read()
    if sep:
        return fromstring(data.decode(), dtype=dtype, count=count, sep=sep)
    return frombuffer(data, dtype=dtype, count=count, offset=offset)


def from_dlpack(x, /):
    raise TypeError("from_dlpack is not supported by the pure-python shim")


def _arr_values_with_mask(a, shape):
    return _broadcast_values(a, shape)


def where(condition, x=None, y=None):
    if x is None and y is None:
        return nonzero(condition)
    cond = asarray(condition)
    shape = _broadcast_shapes(cond._shape, *_non_none_shapes(x, y))
    cv = _broadcast_values(cond, shape)
    xv = _broadcast_values(asarray(x), shape)
    yv = _broadcast_values(asarray(y), shape)
    dt = result_type(asarray(x), asarray(y))
    conv = _cast_fn(dt)
    flat = [conv(a if c else b) for c, a, b in zip(cv, xv, yv)]
    return ndarray._make(flat, shape, dt)


def _non_none_shapes(*objs):
    return [asarray(o)._shape for o in objs if o is not None]


def nonzero(a):
    arr = asarray(a)
    if arr.ndim == 0:
        raise ValueError("Calling nonzero on 0d arrays is not allowed. Use "
                         "np.atleast_1d(scalar).nonzero() instead.")
    if arr.ndim == 1:
        return (ndarray._make([i for i, v in enumerate(arr._values()) if v],
                              (sum(1 for v in arr._values() if v),), dtype('l')),)
    out = [[] for _ in range(arr.ndim)]
    for idx in _idx_tuple(arr._shape):
        if arr[idx]:
            for d, i in enumerate(idx):
                out[d].append(i)
    return tuple(ndarray._make(o, (len(o),), dtype('l')) for o in out)


def argwhere(a):
    nz = nonzero(a)
    n = len(nz[0]) if nz else 0
    flat = []
    for i in range(n):
        flat.extend(int(nz[d][i]) for d in range(len(nz)))
    return ndarray._make(flat, (n, len(nz)), dtype('l'))


def count_nonzero(a, axis=None, keepdims=False):
    arr = asarray(a)
    mask = arr != 0
    return mask.sum(axis=axis, keepdims=keepdims)


def bincount(x, weights=None, minlength=0):
    arr = asarray(x)
    if arr.ndim != 1:
        raise ValueError("object of too small depth for desired array")
    vals = [int(v) for v in arr._values()]
    n = max((max(vals) + 1) if vals else 0, minlength)
    if weights is None:
        out = [0] * n
        for v in vals:
            out[v] += 1
        return ndarray._make(out, (n,), dtype('l'))
    w = asarray(weights)._values()
    out = [0.0] * n
    for v, wv in zip(vals, w):
        out[v] += wv
    return ndarray._make(out, (n,), dtype('d'))


# ---------------------------------------------------------------------------
# shape manipulation
# ---------------------------------------------------------------------------
def concatenate(arrays, axis=0, out=None, dtype=None, casting='same_kind'):
    arrays = [asarray(a) for a in arrays]
    arrays = [a for a in arrays if a.size or a.ndim]
    if not arrays:
        raise ValueError("need at least one array to concatenate")
    if axis is None:
        flat = []
        for a in arrays:
            flat.extend(a._values())
        dt = _DT(dtype) if dtype is not None else _promote_all(arrays)
        return ndarray._make([_cast_value(v, dt) for v in flat], (len(flat),), dt)
    axis = _normalize_axis(axis, arrays[0].ndim)
    shape = list(arrays[0]._shape)
    shape[axis] = sum(a._shape[axis] for a in arrays)
    dt = _DT(dtype) if dtype is not None else _promote_all(arrays)
    result = zeros(shape, dtype=dt)
    offset = 0
    for a in arrays:
        idx = [slice(None)] * len(shape)
        idx[axis] = slice(offset, offset + a._shape[axis])
        result[tuple(idx)] = a
        offset += a._shape[axis]
    if out is not None:
        out._assign(result)
        return out
    return result


def _promote_all(arrays):
    out = arrays[0]._dtype
    for a in arrays[1:]:
        out = dtype(_common_char(out._char, a._dtype._char))
    return out


def stack(arrays, axis=0, out=None, dtype=None, casting='same_kind'):
    arrays = [asarray(a) for a in arrays]
    axis = _normalize_axis(axis, arrays[0].ndim + 1)
    expanded = []
    for a in arrays:
        idx = [slice(None)] * a.ndim
        idx.insert(axis, None)
        expanded.append(a[tuple(idx)])
    return concatenate(expanded, axis=axis, out=out, dtype=dtype)


def vstack(tup, dtype=None):
    return concatenate([a.reshape(-1, *asarray(a)._shape[1:]) if asarray(a).ndim > 1
                        else asarray(a).reshape(1, -1) for a in tup],
                       axis=0, dtype=dtype)


def hstack(tup, dtype=None):
    arrays = [asarray(a) for a in tup]
    if arrays and arrays[0].ndim > 1:
        return concatenate(arrays, axis=1, dtype=dtype)
    return concatenate(arrays, axis=0, dtype=dtype)


def dstack(tup):
    arrays = [asarray(a) for a in tup]
    return concatenate([a.reshape(a._shape + (1,), ) for a in arrays], axis=2)


def column_stack(tup):
    arrays = [asarray(a) for a in tup]
    cols = [a.reshape(-1, 1) if a.ndim < 2 else a for a in arrays]
    return concatenate(cols, axis=1)


def _split_impl(ary, indices_or_sections, axis=0):
    ary = asarray(ary)
    axis = _normalize_axis(axis, ary.ndim)
    n = ary._shape[axis]
    if isinstance(indices_or_sections, int):
        sections = indices_or_sections
        if sections <= 0:
            raise ValueError("number sections must be larger than 0.")
        if n % sections:
            raise ValueError("array split does not result in an equal division")
        bounds = [i * (n // sections) for i in range(sections + 1)]
    else:
        bounds = [0] + list(indices_or_sections) + [n]
    out = []
    for start, stop in zip(bounds[:-1], bounds[1:]):
        idx = [slice(None)] * ary.ndim
        idx[axis] = slice(start, stop)
        out.append(ary[tuple(idx)])
    return out


def split(ary, indices_or_sections, axis=0):
    return _split_impl(ary, indices_or_sections, axis)


def array_split(ary, indices_or_sections, axis=0):
    ary = asarray(ary)
    axis = _normalize_axis(axis, ary.ndim)
    n = ary._shape[axis]
    if not isinstance(indices_or_sections, int):
        return _split_impl(ary, indices_or_sections, axis)
    sections = indices_or_sections
    base, extra = divmod(n, sections)
    bounds = [0]
    for i in range(sections):
        bounds.append(bounds[-1] + base + (1 if i < extra else 0))
    out = []
    for start, stop in zip(bounds[:-1], bounds[1:]):
        idx = [slice(None)] * ary.ndim
        idx[axis] = slice(start, stop)
        out.append(ary[tuple(idx)])
    return out


def repeat(a, repeats, axis=None):
    return asarray(a).repeat(repeats, axis=axis)


def take(a, indices, axis=None, out=None, mode='raise'):
    arr = asarray(a)
    if isinstance(indices, (int, integer)) or \
            (isinstance(indices, generic) and indices.dtype.kind in 'iu'):
        idx = [int(indices)]
    else:
        idx = _as_index_list(indices)
    if axis is None:
        flat = arr.ravel()
        n = flat.size
        vals = []
        for i in idx:
            j = i + n if i < 0 else i
            if mode == 'wrap':
                j %= n
            elif mode == 'clip':
                j = min(max(j, 0), n - 1)
            if not (0 <= j < n):
                raise IndexError("index %d is out of bounds for size %d"
                                 % (i, n))
            vals.append(flat._flat[flat._offset + j])
        result = ndarray._make(vals, (len(vals),), arr._dtype)
    else:
        axis = _normalize_axis(axis, arr.ndim)
        pieces = []
        for i in idx:
            j = i + arr._shape[axis] if i < 0 else i
            if not (0 <= j < arr._shape[axis]):
                raise IndexError("index %d is out of bounds" % i)
            sub_idx = [slice(None)] * arr.ndim
            sub_idx[axis] = j
            pieces.append(arr[tuple(sub_idx)])
        result = stack(pieces, axis=axis)
    if out is not None:
        out._assign(result)
        return out
    return result


def put(a, ind, v, mode='raise'):
    arr = asarray(a)
    flat = arr.ravel()
    vals = _as_sequence(v)
    for i, val in zip(_as_index_list(ind), vals):
        flat._flat[flat._offset + int(i)] = _cast_value(val, arr._dtype)


def putmask(a, mask, values):
    arr = asarray(a)
    m = broadcast_to(asarray(mask), arr._shape)._values()
    vals = _broadcast_values(asarray(values), arr._shape)
    positions = arr._positions()
    for p, keep, val in zip(positions, m, vals):
        if keep:
            arr._flat[p] = _cast_value(val, arr._dtype)


def copyto(dst, src, casting='same_kind', where=True):
    d = asarray(dst)
    if where is True:
        d._assign(src)
        return None
    m = broadcast_to(asarray(where), d._shape)._values()
    vals = _broadcast_values(asarray(src), d._shape)
    for p, keep, val in zip(d._positions(), m, vals):
        if keep:
            d._flat[p] = _cast_value(val, d._dtype)
    return None


def fill_diagonal(a, val, wrap=False):
    a = asarray(a)
    n = min(a._shape[0], a._shape[1])
    for i in range(n):
        a[i, i] = val


def diagonal(a, offset=0, axis1=0, axis2=1):
    a = asarray(a)
    if a.ndim < 2:
        raise ValueError("diag requires an array of at least two dimensions")
    axis1 = _normalize_axis(axis1, a.ndim)
    axis2 = _normalize_axis(axis2, a.ndim)
    rest = [i for i in range(a.ndim) if i not in (axis1, axis2)]
    remaining_shape = tuple(a._shape[i] for i in rest)
    n1, n2 = a._shape[axis1], a._shape[axis2]
    if offset >= 0:
        length = max(0, min(n1, n2 - offset))
    else:
        length = max(0, min(n1 + offset, n2))
    out_shape = remaining_shape + (length,)
    flat = []
    for rest_idx in _idx_tuple(remaining_shape):
        for k in range(length):
            idx = [0] * a.ndim
            for d, i in zip(rest, rest_idx):
                idx[d] = i
            if offset >= 0:
                idx[axis1], idx[axis2] = k, k + offset
            else:
                idx[axis1], idx[axis2] = k - offset, k
            flat.append(a._flat[_pos_of(a, tuple(idx))])
    return ndarray._make(flat, out_shape, a._dtype)


def _pos_of(a, idx):
    pos = a._offset
    for i, s in zip(idx, a._strides):
        pos += i * s
    return pos


def trace(a, offset=0, axis1=0, axis2=1, dtype=None, out=None):
    d = diagonal(a, offset=offset, axis1=axis1, axis2=axis2)
    return d.sum(axis=-1, dtype=dtype, out=out)


def _dot_2d(a, b):
    an, am = a._shape
    bn, bm = b._shape
    if am != bn:
        raise ValueError("shapes %s and %s not aligned" % (a._shape, b._shape))
    dt = dtype(_common_char(a._dtype._char, b._dtype._char))
    conv = _cast_fn(dt)
    av = a._values()
    bv = b._values()
    out = [0] * (an * bm)
    for i in range(an):
        arow = av[i * am:(i + 1) * am]
        for j in range(bm):
            acc = 0
            for k in range(am):
                acc += arow[k] * bv[k * bm + j]
            out[i * bm + j] = conv(acc)
    return ndarray._make(out, (an, bm), dt)


def dot(a, b, out=None):
    a = asarray(a)
    b = asarray(b)
    if a.ndim == 0 or b.ndim == 0:
        result = a * b
    elif a.ndim == 1 and b.ndim == 1:
        if a._shape[0] != b._shape[0]:
            raise ValueError("shapes %s and %s not aligned" % (a._shape, b._shape))
        dt = dtype(_common_char(a._dtype._char, b._dtype._char))
        acc = 0
        for x, y in zip(a._values(), b._values()):
            acc += x * y
        result = _scalar_from(_cast_fn(dt)(acc), dt)
    elif a.ndim == 2 and b.ndim == 2:
        result = _dot_2d(a, b)
    elif b.ndim == 1:
        result = dot(a, b.reshape(b._shape[0], 1)).reshape(a._shape[:-1])
    else:
        # a: (..., n), b: (..., n, m) -> sum over a's last axis
        result = _tensordot_last(a, b)
    if out is not None:
        out._assign(result)
        return out
    return result


def _tensordot_last(a, b):
    a2 = a.reshape(-1, a._shape[-1])
    b2 = _move_axis_last2first(b)
    res = _dot_2d(a2, b2)
    out_shape = a._shape[:-1] + b._shape[:-2] + (b._shape[-1],)
    return res.reshape(out_shape)


def _move_axis_last2first(b):
    b = asarray(b)
    order = [b.ndim - 2] + list(range(b.ndim - 2)) + [b.ndim - 1]
    return _transpose(b, order).reshape(b._shape[-2], -1)


def vdot(a, b):
    a = asarray(a).ravel()
    b = asarray(b).ravel()
    if a.size != b.size:
        raise ValueError("cannot compute dot product: shapes not aligned")
    acc = 0
    for x, y in zip(a._values(), b._values()):
        if isinstance(x, complex) or isinstance(y, complex):
            acc += complex(x) * complex(y).conjugate()
        else:
            acc += x * y
    return _scalar_from(acc, dtype(_common_char(a._dtype._char,
                                                b._dtype._char)))


def inner(a, b):
    a = asarray(a)
    b = asarray(b)
    if a.ndim == 0 or b.ndim == 0:
        return a * b
    if a._shape[-1] != b._shape[-1]:
        raise ValueError("shapes %s and %s not aligned" % (a._shape, b._shape))
    res = _tensordot_last(a, _transpose(b, list(range(b.ndim - 1)) +
                                        [b.ndim - 1]))
    out_shape = a._shape[:-1] + b._shape[:-1]
    return asarray(res).reshape(out_shape) if out_shape else res


def outer(a, b, out=None):
    a = asarray(a).ravel()
    b = asarray(b).ravel()
    res = _binary_outer(a, b)
    if out is not None:
        out._assign(res)
        return out
    return res


def _binary_outer(a, b):
    dt = dtype(_common_char(a._dtype._char, b._dtype._char))
    conv = _cast_fn(dt)
    av = a._values()
    bv = b._values()
    flat = [conv(x * y) for x in av for y in bv]
    return ndarray._make(flat, (len(av), len(bv)), dt)


def matmul(a, b, out=None, **kwargs):
    a = asarray(a)
    b = asarray(b)
    if a.ndim == 0 or b.ndim == 0:
        raise ValueError("matmul: Input operand does not have enough dimensions")
    if a.ndim == 1:
        a = a.reshape(1, -1)
        squeeze_a = True
    else:
        squeeze_a = False
    if b.ndim == 1:
        b = b.reshape(-1, 1)
        squeeze_b = True
    else:
        squeeze_b = False
    if a._shape[-1] != b._shape[-2]:
        raise ValueError("matmul: Input operand 1 has a mismatch in its core "
                         "dimension 0, with gufunc signature (n?,k),(k,m?)->(n?,m?)")
    if a.ndim == 2 and b.ndim == 2:
        res = _dot_2d(a, b)
    else:
        batch = _broadcast_shapes(a._shape[:-2], b._shape[:-2])
        res = _batched_matmul(a, b, batch)
    if squeeze_a:
        res = res.reshape(res._shape[1:])
    if squeeze_b:
        res = res.reshape(res._shape[:-1])
    if out is not None:
        out._assign(res)
        return out
    return res


def _batched_matmul(a, b, batch):
    rows = a._shape[-2]
    cols = b._shape[-1]
    k = a._shape[-1]
    ab = broadcast_to(a, batch + a._shape[-2:])
    bb = broadcast_to(b, batch + b._shape[-2:])
    out = []
    dt = dtype(_common_char(a._dtype._char, b._dtype._char))
    conv = _cast_fn(dt)
    for i in range(int(_prod(batch))):
        m1 = ab.reshape(-1, rows, k)[i]
        m2 = bb.reshape(-1, k, cols)[i]
        res = _dot_2d(m1, m2)
        out.extend(res._values())
    return ndarray._make(out, tuple(batch) + (rows, cols), dt)


def _einsum(subscripts, *operands, out=None, dtype=None, order='K',
            casting='safe', optimize=False):
    operands = [asarray(o) for o in operands]
    if '->' in subscripts:
        lhs, rhs = subscripts.split('->')
    else:
        lhs, rhs = subscripts, None
    in_specs = lhs.replace(' ', '').split(',')
    if rhs is not None:
        rhs = rhs.replace(' ', '')
    # expand ellipses
    expanded_specs = []
    for spec, op in zip(in_specs, operands):
        if '...' in spec:
            n_extra = op.ndim - (len(spec.replace('...', '')))
            names = ['@%d' % i for i in range(n_extra)]
            spec = spec.replace('...', ''.join(names))
        expanded_specs.append(spec)
    if rhs is None:
        counts = {}
        for spec in expanded_specs:
            for ch in spec:
                counts[ch] = counts.get(ch, 0) + 1
        rhs = ''.join(sorted(ch for ch, c in counts.items() if c == 1))
    elif '...' in rhs:
        all_extra = [ch for ch in expanded_specs[0] if ch == '@']
        rhs = rhs.replace('...', ''.join(ch for ch in expanded_specs[0]
                                         if ch.startswith('@')))
    sizes = {}
    for spec, op in zip(expanded_specs, operands):
        if len(spec) != op.ndim:
            raise ValueError("operand has more dimensions than subscripts "
                             "given, but no ellipsis present")
        for ch, n in zip(spec, op._shape):
            if ch in sizes and sizes[ch] != n:
                if sizes[ch] == 1:
                    sizes[ch] = n
                elif n != 1:
                    raise ValueError("operands could not be broadcast together")
            else:
                sizes[ch] = max(sizes.get(ch, 1), n)
    dt = _DT(dtype) if dtype is not None else _promote_all(operands)
    conv = _cast_fn(dt)
    out_labels = list(rhs)
    contract = [ch for ch in sizes if ch not in out_labels]
    out_shape = tuple(sizes[ch] for ch in out_labels)
    if out_shape == ():
        total = 0
        for cvals in _iter_labels(contract, sizes):
            prod = 1
            for spec, op in zip(expanded_specs, operands):
                prod *= op[_label_index(spec, cvals, sizes)]
            total += prod
        return _scalar_from(conv(total), dt)
    flat = []
    for ovals in _iter_labels(out_labels, sizes):
        total = 0
        for cvals in _iter_labels(contract, sizes):
            allv = dict(ovals)
            allv.update(cvals)
            prod = 1
            for spec, op in zip(expanded_specs, operands):
                prod *= _get_label(op, spec, allv, sizes)
            total += prod
        flat.append(conv(total))
    result = ndarray._make(flat, out_shape, dt)
    if out is not None:
        out._assign(result)
        return out
    return result


def _iter_labels(labels, sizes):
    if not labels:
        yield {}
        return
    for idx in itertools.product(*[range(sizes[ch]) for ch in labels]):
        yield dict(zip(labels, idx))


def _get_label(op, spec, values, sizes):
    idx = []
    for ch in spec:
        idx.append(values[ch] if sizes[ch] != 1 else 0)
    return op._flat[_pos_of(op, tuple(idx))]


def _label_index(spec, values, sizes):
    return tuple(values[ch] if sizes[ch] != 1 else 0 for ch in spec)


def einsum(*operands, out=None, optimize=False, **kwargs):
    return _einsum(*operands, out=out, optimize=optimize, **kwargs)


c_einsum = _einsum


def correlate(a, v, mode='valid'):
    a = asarray(a).ravel()._values()
    v = asarray(v).ravel()._values()
    n, m = len(a), len(v)
    full = []
    for k in range(n + m - 1):
        acc = 0
        for i in range(n):
            j = k - i
            if 0 <= j < m:
                acc += a[i] * v[j]
        full.append(acc)
    if mode == 'full':
        out = full
    elif mode == 'same':
        start = (m - 1) // 2
        out = full[start:start + n]
    else:
        out = full[m - 1:n]
    dt = dtype('d') if not a or isinstance(a[0], float) else dtype('l')
    return ndarray._make([float(x) for x in out], (len(out),), dtype('d'))


correlate2 = correlate


def convolve(a, v, mode='full'):
    a = asarray(a).ravel()._values()
    v = asarray(v).ravel()._values()
    n, m = len(a), len(v)
    full = []
    for k in range(n + m - 1):
        acc = 0
        for i in range(n):
            j = k - i
            if 0 <= j < m:
                acc += a[i] * v[m - 1 - j]
        full.append(acc)
    if mode == 'valid':
        full = full[m - 1:n]
    elif mode == 'same':
        start = (m - 1) // 2
        full = full[start:start + n]
    return ndarray._make([float(x) for x in full], (len(full),), dtype('d'))


def interp(x, xp, fp, left=None, right=None, period=None):
    x_arr = asarray(x)
    xp_v = asarray(xp)._values()
    fp_v = asarray(fp)._values()
    if len(xp_v) != len(fp_v):
        raise ValueError("fp and xp are not of the same length.")
    pairs = sorted(zip(xp_v, fp_v))
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    out = []
    for value in _broadcast_values(x_arr, x_arr._shape or ()):
        v = float(value)
        if xs and v <= xs[0]:
            out.append(left if left is not None else ys[0])
        elif xs and v >= xs[-1]:
            out.append(right if right is not None else ys[-1])
        else:
            for i in range(len(xs) - 1):
                if xs[i] <= v <= xs[i + 1]:
                    span = xs[i + 1] - xs[i]
                    t = 0.0 if span == 0 else (v - xs[i]) / span
                    out.append(ys[i] + t * (ys[i + 1] - ys[i]))
                    break
    return ndarray._make(out, x_arr._shape, dtype('d'))


def interp_complex(x, xp, fp, left=None, right=None, period=None):
    real = interp(x, xp, asarray(fp).real)
    imag = interp(x, xp, asarray(fp).imag)
    return real + 1j * imag


def packbits(a, axis=None, bitorder='big'):
    arr = asarray(a)
    if axis is None:
        flat = [1 if v else 0 for v in arr._values()]
        return _pack_bits(flat, bitorder)
    axis = _normalize_axis(axis, arr.ndim)
    moved = _transpose(arr, [i for i in range(arr.ndim) if i != axis] + [axis])
    rows = moved.reshape(-1, arr._shape[axis])
    packed = [packbits(row, bitorder=bitorder)._values() for row in rows]
    width = len(packed[0]) if packed else 0
    flat = [v for row in packed for v in row]
    out_shape = tuple(moved._shape[:-1]) + (width,)
    result = ndarray._make(flat, (len(rows), width), dtype('B'))
    result = result.reshape(out_shape)
    order = list(range(arr.ndim - 1))
    order.insert(axis, arr.ndim - 1)
    return _transpose(result, order) if arr.ndim > 1 else result


def _pack_bits(bits, bitorder):
    out = []
    for i in range(0, len(bits), 8):
        chunk = bits[i:i + 8]
        if bitorder == 'little':
            chunk = chunk + [0] * (8 - len(chunk))
        else:
            chunk = chunk + [0] * (8 - len(chunk))
        value = 0
        for j, bit in enumerate(chunk):
            if bitorder == 'big':
                value |= (bit & 1) << (7 - j)
            else:
                value |= (bit & 1) << j
        out.append(value)
    return ndarray._make(out, (len(out),), dtype('B'))


def unpackbits(a, axis=None, count=None, bitorder='big'):
    arr = asarray(a)
    if axis is None:
        bits = []
        for v in arr._values():
            bits.extend(_unpack_one(int(v), bitorder))
        if count is not None:
            bits = bits[:count] if count >= 0 else bits[:count]
        return ndarray._make(bits, (len(bits),), dtype('B'))
    axis = _normalize_axis(axis, arr.ndim)
    moved = _transpose(arr, [i for i in range(arr.ndim) if i != axis] + [axis])
    rows = moved.reshape(-1, arr._shape[axis])
    rows_out = []
    for row in rows:
        bits = []
        for v in row._values():
            bits.extend(_unpack_one(int(v), bitorder))
        rows_out.append(bits)
    width = len(rows_out[0]) if rows_out else 0
    flat = [v for row in rows_out for v in row]
    result = ndarray._make(flat, (len(rows_out), width), dtype('B'))
    out_shape = tuple(moved._shape[:-1]) + (width,)
    result = result.reshape(out_shape)
    order = list(range(arr.ndim - 1))
    order.insert(axis, arr.ndim - 1)
    return _transpose(result, order) if arr.ndim > 1 else result


def _unpack_one(value, bitorder):
    bits = [(value >> (7 - i if bitorder == 'big' else i)) & 1
            for i in range(8)]
    return bits


def ravel_multi_index(multi_index, dims, mode='raise', order='C'):
    if not isinstance(multi_index, tuple):
        multi_index = tuple(multi_index)
    dims = tuple(dims)
    coords = [asarray(m)._values() for m in multi_index]
    strides = _f_strides(dims) if order == 'F' else _c_strides(dims)
    out = []
    for i in range(len(coords[0]) if coords else 0):
        pos = 0
        for d, c in enumerate(coords):
            idx = int(c[i])
            if idx < 0 or idx >= dims[d]:
                raise ValueError("invalid entry in coordinates array")
            pos += idx * strides[d]
        out.append(pos)
    return ndarray._make(out, (len(out),), dtype('l'))


def unravel_index(indices, shape, order='C'):
    shape = tuple(shape)
    strides = _f_strides(shape) if order == 'F' else _c_strides(shape)
    idx_list = _as_index_list(indices) if isinstance(indices, (ndarray, list)) \
        else [operator.index(indices)]
    cols = [[] for _ in shape]
    for value in idx_list:
        v = int(value)
        for d, s in enumerate(strides):
            cols[d].append((v // s) % shape[d])
    arrays = tuple(ndarray._make(c, (len(c),), dtype('l')) for c in cols)
    if not isinstance(indices, (ndarray, list)):
        return tuple(_scalar_from(c[0], dtype('l')) for c in arrays)
    return arrays


def normalize_axis_index(axis, ndim, msg_prefix=None):
    axis = operator.index(axis)
    if axis < -ndim or axis >= ndim:
        msg = "axis %d is out of bounds for array of dimension %d" % (axis, ndim)
        if msg_prefix:
            msg = "%s: %s" % (msg_prefix, msg)
        raise ValueError(msg)
    return axis + ndim if axis < 0 else axis


def shares_memory(a, b, max_work=None):
    a = asarray(a)
    b = asarray(b)
    return a._flat is b._flat


def may_share_memory(a, b, max_work=None):
    return shares_memory(a, b)


def scalar(dtype, obj):
    dt = _DT(dtype)
    return _scalar_from(obj, dt)


def _reconstruct(subtype, shape, typestr):
    dt = _DT(typestr if isinstance(typestr, str) else typestr)
    return zeros(shape, dtype=dt).view(type=subtype)


def _place(arr, mask, vals):
    putmask(arr, mask, vals)


def _vec_string(a, dtype, method, args=()):
    arr = asarray(a)
    dt = _DT(dtype)
    out = []
    for v in arr._values():
        if isinstance(v, bytes):
            v = v.decode('utf-8', 'replace')
        result = getattr(str(v), method)(*args)
        out.append(result)
    return array(out, dtype=dt).reshape(arr._shape)


# ===========================================================================
# Section 7 -- sorting, statistics and misc multiarray helpers
# ===========================================================================
def sort(a, axis=-1, kind=None, order=None):
    arr = asarray(a)
    if axis is None:
        vals = sorted(arr._values())
        return ndarray._make(vals, (len(vals),), arr._dtype)
    axis = _normalize_axis(axis, arr.ndim)
    if arr.ndim == 1:
        return ndarray._make(sorted(arr._values()), arr._shape, arr._dtype)
    rows = _rows_along(arr, axis)
    sorted_rows = [sorted(r) for r in rows]
    return _rebuild_along(arr, sorted_rows, axis)


def _rows_along(arr, axis):
    outer, n, rows = _axis_rows(arr, axis)
    return rows


def _rebuild_along(arr, rows, axis):
    outer, n, _ = _axis_rows(arr, axis)
    flat = [v for row in rows for v in row]
    result = ndarray._make(flat, tuple(outer) + (n,), arr._dtype)
    order = list(range(arr.ndim))
    order.append(order.pop(axis))
    return _transpose(result, order)


def argsort(a, axis=-1, kind=None, order=None):
    arr = asarray(a)
    if axis is None:
        vals = arr._values()
        return ndarray._make(sorted(range(len(vals)), key=lambda i: vals[i]),
                             (len(vals),), dtype('l'))
    axis = _normalize_axis(axis, arr.ndim)
    if arr.ndim == 1:
        vals = arr._values()
        return ndarray._make(sorted(range(len(vals)), key=lambda i: vals[i]),
                             arr._shape, dtype('l'))
    rows = _rows_along(arr, axis)
    sorted_idx = [sorted(range(len(r)), key=lambda i, r=r: r[i]) for r in rows]
    return _rebuild_along(arr, sorted_idx, axis).astype('l')


def argpartition(a, kth, axis=-1, kind='introselect', order=None):
    return argsort(a, axis=axis)


def partition(a, kth, axis=-1, kind='introselect', order=None):
    return sort(a, axis=axis)


def lexsort(keys, axis=-1):
    if isinstance(keys, tuple):
        key_list = keys
    elif isinstance(keys, ndarray) and keys.ndim > 1:
        key_list = [keys[i] for i in range(keys._shape[0])]
    else:
        key_list = [keys]
    arrays = [asarray(k)._values() for k in key_list]
    n = len(arrays[0]) if arrays else 0
    order = sorted(range(n), key=lambda i: tuple(a[i] for a in arrays[::-1]))
    return ndarray._make(order, (len(order),), dtype('l'))


def searchsorted(a, v, side='left', sorter=None):
    arr = asarray(a).ravel()._values()
    if sorter is not None:
        order = _as_index_list(sorter)
        arr = [arr[i] for i in order]
    vals = _as_sequence(v) if isinstance(v, (list, tuple, ndarray)) else [v]
    vals = [_py_value(x) for x in vals]
    out = []
    import bisect
    for value in vals:
        if side == 'left':
            out.append(bisect.bisect_left(arr, value))
        else:
            out.append(bisect.bisect_right(arr, value))
    if isinstance(v, ndarray):
        return ndarray._make(out, v._shape, dtype('l'))
    if isinstance(v, (list, tuple)):
        return ndarray._make(out, (len(out),), dtype('l'))
    return _scalar_from(out[0], dtype('l'))


def cumsum(a, axis=None, dtype=None, out=None):
    arr = asarray(a)
    dt = _DT(dtype) if dtype is not None else (
        dtype('l') if arr._dtype.kind in '?bB' else arr._dtype)
    if axis is None:
        result = accumulate(arr.ravel(), axis=0, dtype=dt, ufunc=_UFUNCS['add'])
    else:
        result = accumulate(arr, axis=axis, dtype=dt, ufunc=_UFUNCS['add'])
    if out is not None:
        out._assign(result)
        return out
    return result


def cumprod(a, axis=None, dtype=None, out=None):
    arr = asarray(a)
    dt = _DT(dtype) if dtype is not None else (
        dtype('l') if arr._dtype.kind in '?bB' else arr._dtype)
    if axis is None:
        result = accumulate(arr.ravel(), axis=0, dtype=dt,
                            ufunc=_UFUNCS['multiply'])
    else:
        result = accumulate(arr, axis=axis, dtype=dt,
                            ufunc=_UFUNCS['multiply'])
    if out is not None:
        out._assign(result)
        return out
    return result


def _mean_dtype(arr, dtype):
    if dtype is not None:
        return _DT(dtype)
    if arr._dtype.kind in 'biu':
        return dtype('d')
    if arr._dtype.kind == 'c':
        return arr._dtype
    return arr._dtype


def mean(a, axis=None, dtype=None, out=None, keepdims=False, where=True):
    arr = asarray(a)
    dt = _mean_dtype(arr, dtype)
    total = arr.sum(axis=axis, dtype=dt, keepdims=keepdims)
    count = arr.size if axis is None else arr._shape[_normalize_axis(axis, arr.ndim)]
    result = asarray(total) / count if isinstance(total, ndarray) else \
        _scalar_from(total / count, dt)
    if out is not None:
        out._assign(result)
        return out
    return result


def var(a, axis=None, dtype=None, out=None, ddof=0, keepdims=False, where=True):
    arr = asarray(a)
    dt = _mean_dtype(arr, dtype)
    avg = mean(arr, axis=axis, dtype=dt, keepdims=True)
    diff = arr - avg
    sq = diff * diff.conj() if arr._dtype.kind == 'c' else diff * diff
    total = sq.sum(axis=axis, dtype=dt, keepdims=keepdims)
    n = arr.size if axis is None else arr._shape[_normalize_axis(axis, arr.ndim)]
    denom = n - ddof
    if denom <= 0:
        result = full(asarray(total)._shape, nan, dtype='d') if isinstance(total, ndarray) else \
            ndarray._make([nan], (), dtype('d'))
    else:
        result = asarray(total) / denom if isinstance(total, ndarray) else \
            _scalar_from(total / denom, dt)
    if out is not None:
        out._assign(result)
        return out
    return result


def std(a, axis=None, dtype=None, out=None, ddof=0, keepdims=False, where=True):
    v = var(asarray(a), axis=axis, dtype=dtype, ddof=ddof, keepdims=keepdims)
    result = _UFUNCS['sqrt'](v)
    if out is not None:
        out._assign(result)
        return out
    return result


def ptp(a, axis=None, out=None, keepdims=False):
    arr = asarray(a)
    return arr.max(axis=axis, keepdims=keepdims) - \
        arr.min(axis=axis, keepdims=keepdims)


def average(a, axis=None, weights=None, returned=False, keepdims=False):
    arr = asarray(a)
    if weights is None:
        avg = mean(arr, axis=axis, keepdims=keepdims)
        return (avg, arr.sum(axis=axis, keepdims=keepdims)) if returned else avg
    w = asarray(weights)
    sw = w.sum(axis=axis, keepdims=keepdims)
    if axis is None:
        avg = (arr * w).sum() / sw
    else:
        avg = (arr * w).sum(axis=axis, keepdims=keepdims) / sw
    return (avg, sw) if returned else avg


def median(a, axis=None, out=None, overwrite_input=False, keepdims=False):
    arr = asarray(a)
    if axis is None:
        vals = sorted(arr._values())
        n = len(vals)
        if n == 0:
            return _scalar_from(nan, dtype('d'))
        mid = n // 2
        if n % 2:
            return _scalar_from(vals[mid], arr._dtype)
        return _scalar_from((vals[mid - 1] + vals[mid]) / 2.0, dtype('d'))
    axis = _normalize_axis(axis, arr.ndim)
    rows = _rows_along(arr, axis)
    meds = []
    for row in rows:
        vals = sorted(row)
        n = len(vals)
        mid = n // 2
        if n % 2:
            meds.append(vals[mid])
        else:
            meds.append((vals[mid - 1] + vals[mid]) / 2.0)
    outer, n_, _ = _axis_rows(arr, axis)
    result = ndarray._make(meds, outer, dtype('d'))
    if keepdims:
        result = result.reshape(arr._shape[:axis] + (1,) + arr._shape[axis + 1:])
    if out is not None:
        out._assign(result)
        return out
    return result


def clip(a, a_min=_NO_VALUE, a_max=_NO_VALUE, out=None, **kwargs):
    if a_min is _NO_VALUE:
        a_min = kwargs.pop('min', None)
    if a_max is _NO_VALUE:
        a_max = kwargs.pop('max', None)
    arr = asarray(a)
    vals = arr._values()
    lo = None if a_min is None else _py_value(a_min)
    hi = None if a_max is None else _py_value(a_max)
    if isinstance(lo, ndarray):
        lo = lo._values()
        if len(lo) == 1:
            lo = lo[0]
    if isinstance(hi, ndarray):
        hi = hi._values()
        if len(hi) == 1:
            hi = hi[0]
    out_vals = []
    for v in vals:
        if lo is not None and v < lo:
            v = lo
        if hi is not None and v > hi:
            v = hi
        out_vals.append(v)
    result = ndarray._make(out_vals, arr._shape, arr._dtype)
    if out is not None:
        out._assign(result)
        return out
    return result


clip_ = clip


def _round_half_even(value, decimals):
    from decimal import Decimal, ROUND_HALF_EVEN
    quant = Decimal(1).scaleb(-decimals)
    return float(Decimal(value).quantize(quant, rounding=ROUND_HALF_EVEN))


def round(a, decimals=0, out=None):
    arr = asarray(a)
    if arr._dtype.kind in 'iub':
        result = arr.copy()
    else:
        conv = _cast_fn(arr._dtype)
        result = ndarray._make([conv(_round_half_even(float(v), decimals))
                                for v in arr._values()], arr._shape, arr._dtype)
    if out is not None:
        out._assign(result)
        return out
    return result


around = round
round_ = round


def fix(x, out=None):
    return _UFUNCS['trunc'](x, out=out)


def _finite_or_none(v):
    try:
        if v != v or v in (float('inf'), float('-inf')):
            return None
    except TypeError:
        return None
    return v


# ---------------------------------------------------------------------------
# float formatting (dragon4 stand-ins)
# ---------------------------------------------------------------------------
def _trim_float(text, trim, sign, pad_left, pad_right):
    if '.' in text:
        int_part, frac = text.split('.', 1)
    else:
        int_part, frac = text, ''
    if 'e' in frac or 'E' in frac:
        frac, _, exp = frac.replace('E', 'e').partition('e')
    else:
        exp = None
    if trim == 'k':
        frac = frac.rstrip('0')
    elif trim == '0':
        pass
    elif trim == '.':
        frac = frac.rstrip('0')
    out = int_part + ('.' + frac if frac else '')
    if exp is not None:
        digits = int(exp)
        if pad_left is not None:
            text_exp = str(abs(digits)).rjust(max(pad_left, 1), '0')
        else:
            text_exp = str(abs(digits))
        out += 'e' + ('+' if digits >= 0 else '-') + text_exp
    if sign:
        out = ('+' if not out.startswith('-') else '') + out
    return out


def dragon4_positional(x, precision=None, unique=True, fractional=True,
                       trim='k', sign=False, pad_left=None,
                       pad_right=None, **kwargs):
    value = float(x)
    if value != value:
        return 'nan'
    if value in (float('inf'), float('-inf')):
        return 'inf' if value > 0 else '-inf'
    if precision is None:
        text = repr(value)
    elif precision == 0:
        text = repr(value)
    else:
        text = '%.*f' % (int(precision), value)
    if 'e' in text or 'E' in text:
        text = '%.*f' % (max(int(precision or 17), 17), value)
    return _trim_float(text, trim, sign, pad_left, pad_right)


def dragon4_scientific(x, precision=None, unique=True, trim='k', sign=False,
                       pad_left=None, exp_size=None, fractional=True,
                       pad_right=None, **kwargs):
    value = float(x)
    if value != value:
        return 'nan'
    if value in (float('inf'), float('-inf')):
        return 'inf' if value > 0 else '-inf'
    prec = 17 if precision is None else int(precision)
    text = '%.*e' % (prec, value)
    mant, _, exp = text.partition('e')
    return _trim_float(mant + 'e' + exp, trim, sign, pad_left, None)


def format_float_positional(x, precision=None, unique=True, fractional=True,
                            trim='k', sign=False, pad_left=None,
                            pad_right=None, min_digits=None):
    return dragon4_positional(x, precision=precision, unique=unique,
                              trim=trim, sign=sign, pad_left=pad_left,
                              pad_right=pad_right)


def format_float_scientific(x, precision=None, unique=True, trim='k',
                            sign=False, pad_left=None, exp_digits=None,
                            min_digits=None):
    return dragon4_scientific(x, precision=precision, unique=unique, trim=trim,
                              sign=sign, pad_left=pad_left)


def format_longfloat(x, precision):
    return '%.*f' % (int(precision), float(x))


# ---------------------------------------------------------------------------
# error state / numeric ops hooks
# ---------------------------------------------------------------------------
_ERR_STATE = {'divide': 'warn', 'over': 'warn', 'under': 'ignore',
              'invalid': 'warn', 'call': 'ignore'}
_NUMERIC_OPS = {}
_STRING_FUNCTION = [None]
_TYPEDICT = [None]
_LEGACY_PRINT_MODE = [0]
_DATETIME_PARSE = [None]
_HANDLER_NAME = 'numpy.core._multiarray_umath._set_numeric_ops'


def geterrobj():
    return [ERR_DEFAULT, 1, None, None, None]


def seterrobj(errobj):
    return None


def set_numeric_ops(**ops):
    old = dict(_NUMERIC_OPS)
    _NUMERIC_OPS.update(ops)
    return old


def set_string_function(f, repr=True):
    _STRING_FUNCTION[0] = f
    return None


def get_handler_name(a=None):
    return object.__repr__(a) if a is not None else 'numpy'


def get_handler_version(a=None):
    return 0


def set_typeDict(dict_):
    _TYPEDICT[0] = dict_
    return None


def set_datetimeparse_function(func):
    _DATETIME_PARSE[0] = func
    return None


def set_legacy_print_mode(mode):
    _LEGACY_PRINT_MODE[0] = mode
    return None


def add_docstring(obj, doc):
    try:
        obj.__doc__ = doc
    except Exception:
        pass
    return None


def _add_newdoc_ufunc(ufunc, doc):
    try:
        ufunc.__doc__ = doc
    except Exception:
        pass
    return None


add_newdoc_ufunc = _add_newdoc_ufunc


def _get_ndarray_c_version():
    return 0x01000009


def _get_madvise_hugepage():
    return False


def _set_madvise_hugepage(enabled):
    return False


def _get_promotion_state():
    return 'legacy'


def _set_promotion_state(state):
    return None


def _using_numpy2_behavior():
    return False


def _set_numpy_warn_if_no_mem_policy(value):
    return value


def _reload_guard():
    return None


def _monotonicity(a, b, c):
    return 0


_flagdict = {
    'C_CONTIGUOUS': 1, 'CONTIGUOUS': 1, 'F_CONTIGUOUS': 2, 'FORTRAN': 2,
    'OWNDATA': 4, 'WRITEABLE': 8, 'ALIGNED': 16, 'WRITEBACKIFCOPY': 32,
    'UPDATEIFCOPY': 32,
}


def _ones_like(a, dtype=None):
    return ones_like(a, dtype=dtype)


def fastCopyAndTranspose(arr):
    return _transpose(asarray(arr))


def compare_chararrays(a1, a2, cmp, rstrip):
    a1 = asarray(a1)
    a2 = asarray(a2)
    ops = {'<': operator.lt, '<=': operator.le, '==': operator.eq,
           '!=': operator.ne, '>=': operator.ge, '>': operator.gt}
    if cmp not in ops:
        raise ValueError("cmp must be one of '<', '<=', '==', '!=', '>=', '>'")
    return ops[cmp](a1, a2)


def get_handler_version_(a=None):
    return 0


def _load_from_filelike(file, itemsize=None, num_columns=None,
                        delimiter=None, comment=None, quote=None,
                        immutable=False, unpack=False, encoding=None,
                        imaginary_unit=None, usecols=None, **kwargs):
    """Rudimentary replacement for the C fast-path of ``np.loadtxt``."""
    if encoding:
        file = (line.decode(encoding) if isinstance(line, bytes) else line
                for line in file)
    rows = []
    for line in file:
        if comment and line.startswith(comment):
            continue
        line = line.strip()
        if not line:
            continue
        if quote and line and line[0] in quote:
            parts = [line[1:-1]]
        else:
            parts = line.split(delimiter) if delimiter else line.split()
        rows.append(parts[:num_columns] if num_columns else parts)
    if num_columns == 1:
        return array(rows)
    return array([tuple(r) for r in rows])


# ---------------------------------------------------------------------------
# datetime helpers
# ---------------------------------------------------------------------------
def datetime_data(dtype, /):
    dt = _DT(dtype)
    unit = dt._unit or 'D'
    return (unit, 1)


_DATETIME_KEYS = ('Y', 'M', 'W', 'D', 'h', 'm', 's', 'ms', 'us', 'ns', 'ps',
                  'fs', 'as')


def datetime_as_string(arr, unit=None, timezone='naive', casting='same_kind'):
    arr = asarray(arr)
    dt = arr._dtype
    target = unit if unit not in (None, 'auto') else (dt._unit or 'D')
    out = []
    for v in arr._values():
        out.append(_format_datetime(int(v), target))
    length = max((len(s) for s in out), default=1)
    return array(out, dtype='U%d' % max(length, 1)).reshape(arr._shape)


class busdaycalendar(metaclass=_DocMeta):
    def __init__(self, weekmask='1111100', holidays=None):
        self.weekmask = weekmask
        self.holidays = () if holidays is None else tuple(
            int(v) for v in asarray(holidays, dtype='M8[D]').astype('l')._values())


def _weekmask_bools(weekmask):
    if isinstance(weekmask, str) and len(weekmask) == 7 and set(weekmask) <= set('01'):
        return [c == '1' for c in weekmask]
    names = {'Mon': 0, 'Tue': 1, 'Wed': 2, 'Thu': 3, 'Fri': 4, 'Sat': 5,
             'Sun': 6}
    flags = [False] * 7
    for token in str(weekmask).replace(',', ' ').split():
        if token in names:
            flags[names[token]] = True
        elif len(token) == 7 and set(token) <= set('01'):
            return [c == '1' for c in token]
    return flags


def _is_busday_value(day, flags, holidays):
    if day in holidays:
        return False
    # 1970-01-01 was a Thursday (weekday 3)
    return flags[(day + 3) % 7]


def is_busday(dates, weekmask='1111100', holidays=None, busdaycal=None,
              out=None):
    if busdaycal is not None:
        weekmask, holidays = busdaycal.weekmask, busdaycal.holidays
    flags = _weekmask_bools(weekmask)
    hol = set() if holidays is None else set(
        int(v) for v in asarray(holidays, dtype='M8[D]').astype('l')._values())
    days = asarray(asarray(dates).astype('M8[D]').astype('l'))._values()
    result = array([_is_busday_value(int(d), flags, hol) for d in days],
                   dtype='?').reshape(asarray(dates)._shape)
    if out is not None:
        out._assign(result)
        return out
    return result


def busday_count(begindates, enddates, weekmask='1111100', holidays=None,
                 busdaycal=None, out=None):
    if busdaycal is not None:
        weekmask, holidays = busdaycal.weekmask, busdaycal.holidays
    flags = _weekmask_bools(weekmask)
    hol = set() if holidays is None else set(
        int(v) for v in asarray(holidays, dtype='M8[D]').astype('l')._values())
    begin = asarray(asarray(begindates).astype('M8[D]').astype('l'))._values()
    end = asarray(asarray(enddates).astype('M8[D]').astype('l'))._values()
    out_vals = []
    for b, e in zip(begin, end):
        b, e = int(b), int(e)
        step = 1 if e >= b else -1
        total = 0
        for day in range(b, e, step):
            if _is_busday_value(day, flags, hol):
                total += step
        out_vals.append(total)
    return ndarray._make(out_vals, (len(out_vals),), dtype('l'))


def busday_offset(dates, offsets, roll='raise', weekmask='1111100',
                  holidays=None, busdaycal=None, out=None):
    if busdaycal is not None:
        weekmask, holidays = busdaycal.weekmask, busdaycal.holidays
    flags = _weekmask_bools(weekmask)
    hol = set() if holidays is None else set(
        int(v) for v in asarray(holidays, dtype='M8[D]').astype('l')._values())
    days = asarray(asarray(dates).astype('M8[D]').astype('l'))._values()
    offs = _broadcast_values(asarray(offsets), asarray(offsets)._shape or ())
    out_vals = []
    for day, off in zip(days, offs if len(offs) == len(days) else
                        [offs[0]] * len(days)):
        d = int(day)
        if not _is_busday_value(d, flags, hol):
            if roll in ('raise',):
                raise ValueError("Non-business day date in busday_offset")
            if roll in ('nat',):
                out_vals.append(_NAT)
                continue
            step = -1 if roll in ('backward', 'preceding',
                                  'modifiedpreceding') else 1
            while not _is_busday_value(d, flags, hol):
                d += step
        remaining = int(off)
        step = 1 if remaining >= 0 else -1
        while remaining != 0:
            d += step
            if _is_busday_value(d, flags, hol):
                remaining -= step
        out_vals.append(d)
    return array(out_vals, dtype='M8[D]').reshape(asarray(dates)._shape)


# ===========================================================================
# Section 8 -- broadcasting helpers and iterators
# ===========================================================================
class broadcast(metaclass=_DocMeta):
    """Minimal ``np.broadcast`` -- broadcast several arrays together."""

    def __init__(self, *args):
        self._arrays = [asarray(a) for a in args]
        self.shape = _broadcast_shapes(*[a._shape for a in self._arrays])
        self.ndim = len(self.shape)
        self.size = int(_prod(self.shape))
        self._bcast = [broadcast_to(a, self.shape) for a in self._arrays]
        self._pos = 0
        self.index = 0

    def __iter__(self):
        return self

    def __next__(self):
        if self._pos >= self.size:
            raise StopIteration
        vals = tuple(_scalar_from(a._flat[a._offset + self._pos], a._dtype)
                     for a in self._bcast)
        self._pos += 1
        self.index = self._pos
        return vals

    def reset(self):
        self._pos = 0
        self.index = 0

    @property
    def iters(self):
        return tuple(flatiter(a) for a in self._bcast)

    @property
    def numiter(self):
        return len(self._bcast)

    def __repr__(self):
        return '<numpy.broadcast object at %#x>' % id(self)


class nditer(metaclass=_DocMeta):
    """A small subset of ``np.nditer`` (enough for pure-python consumers)."""

    def __init__(self, op, flags=None, op_flags=None, op_dtypes=None,
                 order='K', casting='safe', buffersize=None, op_axes=None,
                 itershape=None, shape=None, **kwargs):
        operands = op if isinstance(op, (tuple, list)) else (op,)
        self._ops = [asarray(o) for o in operands]
        given = itershape if itershape is not None else shape
        if given is not None:
            given = tuple(int(v) for v in given)
        self.shape = given if given is not None else \
            _broadcast_shapes(*[a._shape for a in self._ops])
        self.ndim = len(self.shape)
        self.itersize = int(_prod(self.shape))
        self._bcast = [broadcast_to(a, self.shape) for a in self._ops]
        self._pos = 0
        self._started = False
        self.flags = flags or {}
        self.finished = False
        self.has_delayed_bufalloc = False
        self.has_index = False
        self.has_multi_index = True
        self.iterationneedsapi = True
        self.operands = tuple(self._bcast)

    def __iter__(self):
        return self

    def __next__(self):
        if self._pos >= self.itersize:
            self.finished = True
            raise StopIteration
        self._pos += 1
        if len(self._bcast) == 1:
            return _scalar_from(self._bcast[0]._flat[self._bcast[0]._offset +
                                                     self._pos - 1],
                                self._bcast[0]._dtype)
        return tuple(_scalar_from(a._flat[a._offset + self._pos - 1], a._dtype)
                     for a in self._bcast)

    @property
    def value(self):
        pos = max(self._pos - 1, 0)
        if len(self._bcast) == 1:
            return _scalar_from(self._bcast[0]._flat[self._bcast[0]._offset +
                                                     pos],
                                self._bcast[0]._dtype)
        return tuple(_scalar_from(a._flat[a._offset + pos], a._dtype)
                     for a in self._bcast)

    @property
    def multi_index(self):
        pos = max(self._pos - 1, 0)
        idx = []
        for n in reversed(self.shape):
            idx.append(pos % n if n else 0)
            pos //= n if n else 1
        return tuple(reversed(idx))

    @property
    def itviews(self):
        return list(self._bcast)

    @property
    def index(self):
        return max(self._pos - 1, 0)

    def reset(self):
        self._pos = 0
        self.finished = False

    def close(self):
        self.finished = True

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __repr__(self):
        return '<numpy.nditer object at %#x>' % id(self)


def nested_iters(*args, **kwargs):
    raise NotImplementedError("nested_iters is not implemented by the shim")


def broadcast_shapes(*args):
    return _broadcast_shapes(*[tuple(a) for a in args])


def frompyfunc(func, nin, nout, identity=None):
    if nout == 1:
        def call(*a):
            return func(*a)
    else:
        def call(*a):
            return func(*a)
    uf = ufunc(getattr(func, '__name__', 'frompyfunc'), nin, nout, call,
               out_kind='same')
    return uf


def vectorize(pyfunc, otypes=None, doc=None, excluded=None, cache=False,
              signature=None):
    def wrapped(*args, **kwargs):
        arrays = [asarray(a) for a in args]
        shape = _broadcast_shapes(*[a._shape for a in arrays])
        cols = [_broadcast_values(a, shape) for a in arrays]
        out = [pyfunc(*vals, **kwargs) for vals in zip(*cols)]
        dt = otypes[0] if otypes else _infer_dtype(out)
        return array(out, dtype=dt).reshape(shape)
    wrapped.__doc__ = doc
    wrapped.pyfunc = pyfunc
    return wrapped


class _ArrayFunctionDispatcher:
    """Mirror of NumPy's C type: ``(dispatcher, implementation)``."""

    def __init__(self, dispatcher, implementation):
        self._dispatcher = dispatcher
        self._implementation = implementation
        functools.update_wrapper(self, implementation)

    def __call__(self, *args, **kwargs):
        return self._implementation(*args, **kwargs)

    def __repr__(self):
        return '<dispatched %s>' % getattr(self, '__name__', 'function')


# ===========================================================================
# Section 9 -- FFT kernels (numpy.fft._pocketfft_internal)
# ===========================================================================
def _dft(x, sign=-1):
    """Unnormalised DFT of a list of complex numbers."""
    n = len(x)
    if n == 0:
        return []
    if n == 1:
        return [complex(x[0])]
    if n & (n - 1) == 0:
        even = _dft(x[0::2], sign)
        odd = _dft(x[1::2], sign)
        out = [0j] * n
        half = n // 2
        for k in range(half):
            t = cmath.exp(sign * 2j * math.pi * k / n) * odd[k]
            out[k] = even[k] + t
            out[k + half] = even[k] - t
        return out
    twiddle = [cmath.exp(sign * 2j * math.pi * k / n) for k in range(n)]
    out = []
    for k in range(n):
        acc = 0j
        for j in range(n):
            acc += x[j] * twiddle[(j * k) % n]
        out.append(acc)
    return out


def _fft_execute(a, is_real, is_forward, fct):
    arr = asarray(a)
    if arr.ndim == 0:
        arr = arr.reshape(1)
    n = arr._shape[-1]
    lead = arr._shape[:-1]
    rows = arr.reshape(-1, n) if lead else arr.reshape(1, n)
    out_rows = []
    if is_real and is_forward:
        keep = n // 2 + 1
        for row in rows:
            spec = _dft([float(_py_value(v)) for v in row._values()], -1)
            out_rows.append([v * fct for v in spec[:keep]])
        return array(out_rows, dtype='D').reshape(tuple(lead) + (keep,))
    if is_real and not is_forward:
        for row in rows:
            spec = [complex(_py_value(v)) for v in row._values()]
            full = [0j] * n
            full[0] = complex(spec[0].real) if spec else 0j
            for k in range(1, min(len(spec), n // 2 + 1)):
                full[k] = spec[k]
            for k in range(1, (n + 1) // 2):
                full[n - k] = full[k].conjugate()
            vals = _dft(full, +1)
            out_rows.append([v.real * fct for v in vals])
        return array(out_rows, dtype='d').reshape(tuple(lead) + (n,))
    sign = -1 if is_forward else +1
    for row in rows:
        vals = _dft([complex(_py_value(v)) for v in row._values()], sign)
        out_rows.append([v * fct for v in vals])
    return array(out_rows, dtype='D').reshape(tuple(lead) + (n,))


# ===========================================================================
# Section 10 -- linear algebra kernels (numpy.linalg._umath_linalg)
# ===========================================================================
def _matmul_py(a, b):
    n = len(a)
    k = len(b)
    cols = len(b[0]) if b else 0
    out = []
    for i in range(n):
        row = []
        for j in range(cols):
            acc = 0
            for t in range(k):
                acc += a[i][t] * b[t][j]
            row.append(acc)
        out.append(row)
    return out


def _identity_py(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def _transpose_py(m):
    if not m:
        return []
    return [[m[i][j] for i in range(len(m))] for j in range(len(m[0]))]


def _conj_t(m):
    return [[complex(m[i][j]).conjugate() for i in range(len(m))]
            for j in range(len(m[0]))]


def _lu(m):
    n = len(m)
    lu = [[m[i][j] for j in range(n)] for i in range(n)]
    perm = list(range(n))
    sign = 1
    for k in range(n):
        piv = k
        for i in range(k + 1, n):
            if abs(lu[i][k]) > abs(lu[piv][k]):
                piv = i
        if abs(lu[piv][k]) == 0:
            return lu, perm, 0
        if piv != k:
            lu[k], lu[piv] = lu[piv], lu[k]
            perm[k], perm[piv] = perm[piv], perm[k]
            sign = -sign
        for i in range(k + 1, n):
            lu[i][k] = lu[i][k] / lu[k][k]
            f = lu[i][k]
            for j in range(k + 1, n):
                lu[i][j] -= f * lu[k][j]
    return lu, perm, sign


def _lu_solve(lu, perm, rhs):
    n = len(lu)
    y = [rhs[perm[i]] for i in range(n)]
    for i in range(n):
        for j in range(i):
            y[i] -= lu[i][j] * y[j]
    x = [0] * n
    for i in reversed(range(n)):
        acc = y[i]
        for j in range(i + 1, n):
            acc -= lu[i][j] * x[j]
        if lu[i][i] == 0:
            raise ZeroDivisionError("singular matrix")
        x[i] = acc / lu[i][i]
    return x


def _solve_matrix(a, rhs_cols):
    lu, perm, sign = _lu(a)
    if sign == 0:
        raise ZeroDivisionError("singular matrix")
    return [_lu_solve(lu, perm, col) for col in rhs_cols]


def _det_matrix(a):
    lu, perm, sign = _lu(a)
    if sign == 0:
        return 0
    det = sign
    for i in range(len(lu)):
        det *= lu[i][i]
    return det


def _inv_matrix(a):
    n = len(a)
    cols = _solve_matrix(a, _identity_py(n))
    return _transpose_py(cols)


def _cholesky_matrix(a, upper=False):
    n = len(a)
    low = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            acc = complex(a[i][j])
            for k in range(j):
                acc -= low[i][k] * complex(low[j][k]).conjugate()
            if i == j:
                if acc.real <= 0:
                    raise ValueError("Matrix is not positive definite")
                low[i][j] = math.sqrt(acc.real)
            else:
                low[i][j] = acc / low[j][j]
    if upper:
        return _conj_t(low)
    return low


def _qr_householder(a):
    """LAPACK geqrf: overwrite ``a`` in place, return the reflector scalars."""
    m = len(a)
    n = len(a[0]) if m else 0
    k = min(m, n)
    tau = []
    for j in range(k):
        x = [a[i][j] for i in range(j, m)]
        norm = math.sqrt(sum(abs(v) ** 2 for v in x))
        if norm == 0:
            tau.append(0.0)
            continue
        alpha = x[0]
        beta = -norm * (1 if alpha == 0 else alpha / abs(alpha))
        v = [alpha - beta] + [x[i] for i in range(1, len(x))]
        vnorm2 = sum(abs(t) ** 2 for t in v)
        if vnorm2 == 0:
            tau.append(0.0)
            continue
        tau.append(2.0 / vnorm2)
        for c in range(j, n):
            dotv = sum(complex(v[i]).conjugate() * a[j + i][c]
                       for i in range(len(v)))
            f = 2 * dotv / vnorm2
            for i in range(len(v)):
                a[j + i][c] -= f * complex(v[i]).conjugate()
        for i in range(1, len(v)):
            a[j + i][j] = v[i]
        a[j][j] = beta
    return tau


def _qr_form_q(a, tau, complete):
    m = len(a)
    n = len(a[0]) if m else 0
    k = min(m, n)
    cols = m if complete else k
    q = [[1.0 if i == j else 0.0 for j in range(cols)] for i in range(m)]
    for j in reversed(range(k)):
        if tau[j] == 0:
            continue
        v = [1] + [a[j + i][j] for i in range(1, m - j)]
        vnorm2 = sum(abs(t) ** 2 for t in v)
        if vnorm2 == 0:
            continue
        for c in range(cols):
            dotv = sum(complex(v[i]).conjugate() * q[j + i][c]
                       for i in range(len(v)))
            f = 2 * dotv / vnorm2
            for i in range(len(v)):
                q[j + i][c] -= f * complex(v[i]).conjugate()
    return q


def _jacobi_eigh(a):
    n = len(a)
    A = [[complex(a[i][j]) for j in range(n)] for i in range(n)]
    v = [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
    for _sweep in range(60):
        off = math.sqrt(sum(abs(A[i][j]) ** 2 for i in range(n)
                            for j in range(n) if i != j))
        if off < 1e-14:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = A[p][q]
                if abs(apq) < 1e-18:
                    continue
                theta = (A[q][q] - A[p][p]) / (2 * apq)
                t = cmath.sqrt(theta * theta + 1)
                t = t if abs(theta + t) > abs(theta - t) else -t
                t = 1.0 / (theta + t) if (theta + t) != 0 else 0j
                c = 1 / math.sqrt(1 + abs(t) ** 2)
                s = t * c
                for k in range(n):
                    akp, akq = A[k][p], A[k][q]
                    A[k][p] = c * akp - s * akq
                    A[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = A[p][k], A[q][k]
                    A[p][k] = c * apk - conj(s) * aqk
                    A[q][k] = conj(s) * apk + c * aqk
                A[p][q] = A[q][p] = 0j
                for k in range(n):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p] = c * vkp - s * vkq
                    v[k][q] = s * vkp + c * vkq
    return [A[i][i] for i in range(n)], v


def conj(z):
    return complex(z).conjugate()


def _qr_complex(m):
    n = len(m)
    q = []
    r = [[0j] * n for _ in range(n)]
    for j in range(n):
        v = [complex(m[i][j]) for i in range(n)]
        for i, qi in enumerate(q):
            r[i][j] = sum(complex(qi[k]).conjugate() * v[k] for k in range(n))
            v = [v[k] - r[i][j] * qi[k] for k in range(n)]
        norm = math.sqrt(sum(abs(x) ** 2 for x in v))
        if norm == 0:
            v = [1.0 if k == j else 0.0 for k in range(n)]
            norm = 1.0
        r[j][j] = norm
        q.append([x / norm for x in v])
    return q, r


def _eigvals_general(a):
    n = len(a)
    A = [[complex(a[i][j]) for j in range(n)] for i in range(n)]
    if n == 0:
        return []
    if n == 1:
        return [A[0][0]]
    hermitian = all(abs(A[i][j] - complex(A[j][i]).conjugate()) < 1e-12
                    for i in range(n) for j in range(n))
    real_sym = all(abs(A[i][j] - A[j][i]) < 1e-12 for i in range(n)
                   for j in range(n)) and all(abs(complex(x).imag) < 1e-15
                                              for row in A for x in row)
    if hermitian or real_sym:
        w, _v = _jacobi_eigh(A)
        return [complex(x) for x in w]
    for _it in range(300):
        if all(abs(A[i][i - 1]) < 1e-13 * (abs(A[i - 1][i - 1]) + abs(A[i][i]) + 1e-30)
               for i in range(1, n)):
            break
        tr = A[n - 2][n - 2] + A[n - 1][n - 1]
        det = A[n - 2][n - 2] * A[n - 1][n - 1] - A[n - 2][n - 1] * A[n - 1][n - 2]
        disc = cmath.sqrt(tr * tr - 4 * det)
        m1 = (tr + disc) / 2
        m2 = (tr - disc) / 2
        mu = m1 if abs(m1 - A[n - 1][n - 1]) < abs(m2 - A[n - 1][n - 1]) else m2
        B = [[A[i][j] - (mu if i == j else 0) for j in range(n)] for i in range(n)]
        Q, R = _qr_complex(B)
        A = _matmul_py(R, Q)
        for i in range(n):
            A[i][i] += mu
    out = []
    i = 0
    while i < n:
        if i + 1 < n and abs(A[i + 1][i]) > 1e-10:
            b, c, d, e = A[i][i], A[i][i + 1], A[i + 1][i], A[i + 1][i + 1]
            tr = b + e
            det = b * e - c * d
            disc = cmath.sqrt(tr * tr - 4 * det)
            out.extend([(tr + disc) / 2, (tr - disc) / 2])
            i += 2
        else:
            out.append(complex(A[i][i]))
            i += 1
    return out


def _nullspace(m):
    n = len(m)
    A = [[complex(m[i][j]) for j in range(n)] for i in range(n)]
    pivots = []
    row = 0
    for col in range(n):
        piv = None
        best = 1e-10
        for i in range(row, n):
            if abs(A[i][col]) > best:
                best = abs(A[i][col])
                piv = i
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        pv = A[row][col]
        A[row] = [x / pv for x in A[row]]
        for i in range(n):
            if i != row and A[i][col] != 0:
                f = A[i][col]
                A[i] = [x - f * y for x, y in zip(A[i], A[row])]
        pivots.append(col)
        row += 1
        if row == n:
            break
    free = [c for c in range(n) if c not in pivots]
    if not free:
        return [0j] * n
    vec = [0j] * n
    f = free[0]
    vec[f] = 1.0
    for r, c in enumerate(pivots):
        vec[c] = -A[r][f]
    norm = math.sqrt(sum(abs(x) ** 2 for x in vec)) or 1.0
    return [x / norm for x in vec]


def _eig_matrix(a):
    n = len(a)
    w = _eigvals_general(a)
    cols = []
    for lam in w:
        shifted = [[complex(a[i][j]) - (lam if i == j else 0) for j in range(n)]
                   for i in range(n)]
        cols.append(_nullspace(shifted))
    return w, _transpose_py(cols)


def _orthonormalise(vec, basis):
    v = [complex(x) for x in vec]
    for b in basis:
        proj = sum(complex(b[i]).conjugate() * v[i] for i in range(len(v)))
        v = [v[i] - proj * b[i] for i in range(len(v))]
    norm = math.sqrt(sum(abs(x) ** 2 for x in v))
    if norm < 1e-12:
        return None
    return [x / norm for x in v]


def _complete_columns(cols, rows, total):
    good = []
    for col in cols:
        if col is None:
            good.append(None)
        else:
            good.append(_orthonormalise(col, good))
    out = []
    seed = 0
    for col in good:
        if col is not None:
            out.append(col)
            continue
        while True:
            cand = [1.0 if i == seed % rows else 0.0 for i in range(rows)]
            seed += 1
            vec = _orthonormalise(cand, out)
            if vec is not None:
                out.append(vec)
                break
    while len(out) < total:
        while True:
            cand = [1.0 if i == seed % rows else 0.0 for i in range(rows)]
            seed += 1
            vec = _orthonormalise(cand, out)
            if vec is not None:
                out.append(vec)
                break
    return out


def _svd_matrix(a, full):
    m = len(a)
    n = len(a[0]) if m else 0
    A = [[complex(a[i][j]) for j in range(n)] for i in range(m)]
    AH = _conj_t(A)
    if m >= n:
        w, v = _jacobi_eigh(_matmul_py(AH, A))
        order = sorted(range(n), key=lambda i: -w[i].real)
        s = [math.sqrt(max(w[i].real, 0.0)) for i in order]
        vcols = [[v[r][order[c]] for r in range(n)] for c in range(n)]
        ucols = []
        for c in range(n):
            if s[c] > 1e-12:
                ucols.append([sum(A[r][t] * vcols[c][t] for t in range(n)) / s[c]
                              for r in range(m)])
            else:
                ucols.append(None)
        total = m if full else len(s)
        u = _transpose_py(_complete_columns(ucols, m, total))
        vh = _conj_t(vcols)
        return u, s, vh
    w, u = _jacobi_eigh(_matmul_py(A, AH))
    order = sorted(range(m), key=lambda i: -w[i].real)
    s = [math.sqrt(max(w[i].real, 0.0)) for i in order]
    ucols = [[u[r][order[c]] for r in range(m)] for c in range(m)]
    vcols = []
    for c in range(m):
        if s[c] > 1e-12:
            vcols.append([sum(complex(A[r][t]).conjugate() * ucols[c][r]
                              for r in range(m)) / s[c] for t in range(n)])
        else:
            vcols.append(None)
    v = _transpose_py(_complete_columns(vcols, n, n))
    u_out = ucols if full else [col[:len(s)] for col in ucols]
    return _transpose_py(u_out), s, _conj_t(v)


def _pinv_svd(a):
    u, s, vh = _svd_matrix(a, False)
    ut = _conj_t(u)
    si = [[0j] * len(u) for _ in range(len(s))]
    for i in range(len(s)):
        if s[i] > 1e-12:
            si[i][i] = 1.0 / s[i]
    return _matmul_py(_matmul_py(_transpose_py(vh), si), ut)


def _lstsq_matrix(a, rhs_cols):
    m = len(a)
    n = len(a[0]) if m else 0
    ap = _pinv_svd(a)
    xs = []
    resids = []
    for col in rhs_cols:
        x = [sum(ap[i][j] * col[j] for j in range(m)) for i in range(n)]
        xs.append(x)
        ax = [sum(a[i][t] * x[t] for t in range(n)) for i in range(m)]
        resids.append(math.sqrt(sum(abs(ax[i] - col[i]) ** 2 for i in range(m))))
    _u, s, _vh = _svd_matrix(a, False)
    rank = sum(1 for v in s if v > 1e-12)
    return xs, resids, rank, s


# ---------------------------------------------------------------------------
# batching helpers and gufunc wrappers
# ---------------------------------------------------------------------------
def _matrix_blocks(a):
    arr = asarray(a)
    if arr.ndim < 2:
        raise ValueError("linalg: expected an array with at least 2 dimensions")
    m, n = arr._shape[-2:]
    batch = arr._shape[:-2]
    blocks = []
    if batch:
        flat = arr.reshape((-1, m, n))
        for i in range(flat._shape[0]):
            blocks.append([[flat._flat[_pos_of(flat, (i, r, c))] for c in range(n)]
                           for r in range(m)])
    else:
        blocks.append([[arr._flat[_pos_of(arr, (r, c))] for c in range(n)]
                       for r in range(m)])
    return arr, batch, blocks, m, n


def _pack(blocks, batch, shape):
    flat = [v for block in blocks for row in block for v in row]
    return array(flat).reshape(tuple(batch) + tuple(shape))


def _cast_result_blocks(blocks, complex_ok=False):
    return blocks


class _gufunc:
    def __init__(self, name, fn):
        self.__name__ = name
        self.nin = 2
        self.nout = 1
        self.types = []
        self.ntypes = 0
        self.identity = None
        self._fn = fn

    def __call__(self, *args, signature=None, extobj=None, **kwargs):
        return self._fn(*args)

    def __repr__(self):
        return "<ufunc '%s'>" % self.__name__

    def __str__(self):
        return self.__name__


def _solve1(a, b):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    bb = asarray(b)
    vecs = [bb[i] for i in _idx_tuple(batch)] if batch else [bb]
    out = []
    for mat, vec in zip(blocks, vecs):
        col = [_py_value(v) for v in vec._values()]
        sol = _solve_matrix(mat, [col])
        out.append(list(sol[0]))
    flat = [v for sol in out for v in sol]
    return array(flat).reshape(tuple(batch) + (n,))


def _solve(a, b):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    bb = asarray(b)
    k = bb._shape[-1]
    subs = bb.reshape(tuple(batch) + (n, k))
    out_blocks = []
    for idx in (_idx_tuple(batch) if batch else [()]):
        mat = blocks[len(out_blocks)] if batch else blocks[0]
        sub = subs[idx] if batch else subs
        cols = [[sub[i, j] for i in range(n)] for j in range(k)]
        sols = _solve_matrix(mat, cols)
        out_blocks.append(_transpose_py(sols))
    return _pack(out_blocks, batch, (n, k))


def _inv(a):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    if m != n:
        raise ValueError("Last 2 dimensions of the array must be square")
    return _pack([_inv_matrix(mat) for mat in blocks], batch, (n, n))


def _det(a):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    if m != n:
        raise ValueError("Last 2 dimensions of the array must be square")
    return array([_det_matrix(mat) for mat in blocks]).reshape(batch)


def _slogdet(a):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    signs, logs = [], []
    for mat in blocks:
        d = _det_matrix(mat)
        if d == 0:
            signs.append(0.0)
            logs.append(float('-inf'))
        else:
            signs.append(complex(d) / abs(d) if isinstance(d, complex)
                         else (1.0 if d > 0 else -1.0))
            logs.append(math.log(abs(d)))
    return (array(signs).reshape(batch), array(logs).reshape(batch))


def _cholesky_lo(a):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    return _pack([_cholesky_matrix(mat) for mat in blocks], batch, (n, n))


def _cholesky_up(a):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    return _pack([_cholesky_matrix(mat, upper=True) for mat in blocks],
                 batch, (n, n))


def _qr_raw(a, use_rows):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    work = []
    for mat in blocks:
        work.append([row[:] for row in (mat if use_rows else _transpose_py(mat))])
    wm = n if (not use_rows) else m
    wn = m if (not use_rows) else n
    taus = []
    for mat in work:
        taus.append(_qr_householder(mat))
    # write the factorisation back into ``a`` (numpy reads it afterwards)
    k = min(wm, wn)
    target = asarray(a)
    if batch:
        flat = target.reshape((-1, m, n))
        for bi, mat in enumerate(work):
            block = mat if use_rows else _transpose_py(mat)
            for r in range(m):
                for c in range(n):
                    flat._flat[_pos_of(flat, (bi, r, c))] = \
                        _cast_value(block[r][c], flat._dtype)
    else:
        block = work[0] if use_rows else _transpose_py(work[0])
        for r in range(m):
            for c in range(n):
                target._flat[_pos_of(target, (r, c))] = \
                    _cast_value(block[r][c], target._dtype)
    tau_blocks = [[[taus[i][j] if j < k else 0.0] for j in range(k)]
                  for i in range(len(work))]
    return array([t for row in tau_blocks for v in row for t in v]).reshape(
        tuple(batch) + (k,))


def _qr_raw_m(a):
    return _qr_raw(a, True)


def _qr_raw_n(a):
    return _qr_raw(a, False)


def _qr_complete(a, tau):
    return _qr_form_complete(a, tau, True)


def _qr_reduced(a, tau):
    return _qr_form_complete(a, tau, False)


def _qr_form_complete(a, tau, complete):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    k = min(m, n)
    tvals = asarray(tau)
    out = []
    for i, mat in enumerate(blocks):
        tv = tvals[i] if batch else tvals
        out.append(_qr_form_q([row[:] for row in mat],
                              [_py_value(x) for x in tv._values()][:k],
                              complete))
    return _pack(out, batch, (m, m if complete else k))


def _eigvals(a):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    vals = []
    for mat in blocks:
        vals.extend(_eigvals_general(mat))
    return array(vals).reshape(tuple(batch) + (n,))


def _eigvalsh_lo(a):
    return _eigvalsh(a)


def _eigvalsh_up(a):
    return _eigvalsh(a)


def _eigvalsh(a):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    vals = []
    for mat in blocks:
        w, _v = _jacobi_eigh(mat)
        vals.extend(sorted(float(x.real) for x in w))
    return array(vals).reshape(tuple(batch) + (n,))


def _eig(a):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    ws, vs = [], []
    for mat in blocks:
        w, v = _eig_matrix(mat)
        ws.extend(w)
        vs.append(v)
    w_arr = array(ws).reshape(tuple(batch) + (n,))
    return w_arr, _pack(vs, batch, (n, n))


def _eigh_lo(a):
    return _eigh(a)


def _eigh_up(a):
    return _eigh(a)


def _eigh(a):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    vals, vecs = [], []
    for mat in blocks:
        w, v = _jacobi_eigh(mat)
        order = sorted(range(n), key=lambda i: w[i].real)
        vals.extend(float(w[i].real) for i in order)
        vecs.append([[v[r][order[c]] for r in range(n)] for c in range(n)])
    return array(vals).reshape(tuple(batch) + (n,)), _pack(vecs, batch, (n, n))


def _svd_uv(a, full):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    us, ss, vhs = [], [], []
    for mat in blocks:
        u, s, vh = _svd_matrix(mat, full)
        us.append(u)
        ss.append(s)
        vhs.append(vh)
    k = len(ss[0]) if ss else 0
    u_shape = (len(us[0]), len(us[0][0]) if us[0] else 0) if us else (m, k)
    vh_shape = (len(vhs[0]), len(vhs[0][0]) if vhs[0] else 0) if vhs else (k, n)
    return (_pack(us, batch, u_shape),
            array([x for s in ss for x in s]).reshape(tuple(batch) + (k,)),
            _pack(vhs, batch, vh_shape))


def _svd_m_f(a):
    return _svd_uv(a, True)


def _svd_n_f(a):
    return _svd_uv(a, True)


def _svd_m_s(a):
    return _svd_uv(a, False)


def _svd_n_s(a):
    return _svd_uv(a, False)


def _svd_m(a):
    return _svd_uv(a, False)[1]


def _svd_n(a):
    return _svd_uv(a, False)[1]


def _lstsq(a, b, rcond=None):
    arr, batch, blocks, m, n = _matrix_blocks(a)
    bb = asarray(b)
    one_d = bb.ndim == max(len(batch) + 1, 1) and bb.ndim == arr.ndim - 1
    subs = bb.reshape(tuple(batch) + (m,)) if one_d else \
        bb.reshape(tuple(batch) + (m, bb._shape[-1]))
    out_blocks = []
    resids, ranks, svals = [], [], []
    for i, mat in enumerate(blocks):
        sub = subs[i] if batch else subs
        if one_d:
            cols = [[_py_value(v)] for v in sub._values()]
        else:
            cols = [[sub[r, c] for r in range(m)]
                    for c in range(sub._shape[1])]
        xs, res, rank, s = _lstsq_matrix(mat, cols)
        out_blocks.append(_transpose_py(xs))
        resids.extend(res)
        ranks.append(rank)
        svals.extend(s)
    x_shape = (n,) if one_d else (n, subs._shape[-1])
    x_arr = _pack(out_blocks, batch, x_shape)
    rank_arr = array(ranks).reshape(batch) if batch else \
        _scalar_from(ranks[0], dtype('l'))
    return (x_arr,
            array(resids).reshape((len(resids),)),
            rank_arr,
            array(svals).reshape(tuple(batch) + (min(m, n),)))


def _lstsq_m(a, b, rcond=None):
    return _lstsq(a, b)


def _lstsq_n(a, b, rcond=None):
    return _lstsq(a, b)


# ===========================================================================
# Section 11 -- random number generation (numpy.random.*)
# ===========================================================================
class SeedSequence:
    """Deterministic seed derivation (PCG64 SeedSequence compatible enough)."""

    def __init__(self, entropy=None, spawn_key=(), pool_size=4):
        if entropy is None:
            entropy = int.from_bytes(_pyrandom.randbytes(16), 'little')
        if isinstance(entropy, (list, tuple)):
            entropy = list(entropy)
        elif isinstance(entropy, int) and entropy < 0:
            raise ValueError("SeedSequence entropy must be non-negative")
        self.entropy = entropy
        self.spawn_key = tuple(spawn_key)
        self.pool_size = pool_size
        self.n_children_spawned = 0
        self._pool = self._generate_pool()

    def _entropy_bytes(self):
        if isinstance(self.entropy, int):
            size = max(16, (self.entropy.bit_length() + 7) // 8)
            return self.entropy.to_bytes(size, 'little')
        return b''.join(int(x).to_bytes(4, 'little') for x in self.entropy)

    def _generate_pool(self):
        data = bytearray(self._entropy_bytes())
        for key in self.spawn_key:
            data += int(key).to_bytes(4, 'little')
        pool = []
        counter = 0
        while len(pool) < self.pool_size:
            digest = _hashlib.sha256(bytes(data) + counter.to_bytes(4, 'little'))
            counter += 1
            pool.extend(int.from_bytes(digest[i:i + 4], 'little')
                        for i in range(0, 32, 4))
        return pool[:self.pool_size]

    def generate_state(self, n_words, dtype='uint32'):
        dt = dtype(dtype)
        vals = []
        counter = 0
        while len(vals) < n_words:
            digest = _hashlib.sha256(bytes(str(self._pool).encode()) +
                                     counter.to_bytes(4, 'little'))
            counter += 1
            vals.extend(int.from_bytes(digest[i:i + 4], 'little')
                        for i in range(0, 32, 4))
        vals = vals[:n_words]
        return array(vals, dtype=dt)

    def spawn(self, n_children):
        children = []
        for _ in range(n_children):
            children.append(SeedSequence(self.entropy,
                                         self.spawn_key +
                                         (self.n_children_spawned,),
                                         self.pool_size))
            self.n_children_spawned += 1
        return children

    def __repr__(self):
        return 'SeedSequence(entropy=%r)' % (self.entropy,)


import hashlib as _hashlib


class BitGenerator:
    """Shared behaviour for the pure-python bit generators."""

    def __init__(self, seed=None):
        self._rng = _pyrandom.Random()
        self._seed = seed
        self.seed(seed)

    def seed(self, seed=None):
        if isinstance(seed, SeedSequence):
            state = seed.generate_state(4, dtype='uint32')._values()
            seed = int.from_bytes(b''.join(int(v).to_bytes(4, 'little')
                                           for v in state), 'little')
        self._seed = seed
        self._rng.seed(seed)

    @property
    def state(self):
        return {'bit_generator': type(self).__name__,
                'state': {'version': 3, 'state': self._rng.getstate()},
                'has_uint32': 0, 'uinteger': 0}

    @state.setter
    def state(self, value):
        self._rng.setstate(value['state']['state'])

    def random_raw(self, size=None, output=True):
        if size is None:
            value = self._rng.getrandbits(32)
            return value if output else None
        return array([self._rng.getrandbits(32) for _ in range(int(size))],
                     dtype='L')

    def _random_double(self):
        return self._rng.random()

    def _seed_seq(self):
        return SeedSequence(self._seed if self._seed is not None else 0)


class MT19937(BitGenerator):
    pass


class PCG64(BitGenerator):
    pass


class PCG64DXSM(BitGenerator):
    pass


class Philox(BitGenerator):
    pass


class SFC64(BitGenerator):
    pass


class _DistributionMixin:
    """Shared distributions for RandomState and Generator."""

    def _rng_ref(self):
        raise NotImplementedError

    def _as_shape(self, size):
        if size is None:
            return None
        if isinstance(size, int):
            return (size,)
        return tuple(size)

    def random(self, size=None, dtype=float64, out=None):
        return self.random_sample(size=size)

    def random_sample(self, size=None):
        shape = self._as_shape(size)
        rng = self._rng_ref()
        if shape is None:
            return float64(rng.random())
        n = int(_prod(shape))
        return array([rng.random() for _ in range(n)]).reshape(shape)

    def rand(self, *args):
        return self.random_sample(size=args)

    def sample(self, size=None):
        return self.random_sample(size=size)

    ranf = random_sample
    random_ = random_sample

    def bytes(self, length):
        return self._rng_ref().randbytes(int(length))

    def standard_normal(self, size=None):
        shape = self._as_shape(size)
        rng = self._rng_ref()
        if shape is None:
            return float64(rng.gauss(0.0, 1.0))
        n = int(_prod(shape))
        return array([rng.gauss(0.0, 1.0) for _ in range(n)]).reshape(shape)

    def normal(self, loc=0.0, scale=1.0, size=None):
        shape = self._as_shape(size)
        rng = self._rng_ref()
        if shape is None:
            return float64(rng.gauss(loc, scale))
        n = int(_prod(shape))
        return array([rng.gauss(loc, scale) for _ in range(n)]).reshape(shape)

    def standard_exponential(self, size=None):
        shape = self._as_shape(size)
        rng = self._rng_ref()
        if shape is None:
            return float64(rng.expovariate(1.0))
        n = int(_prod(shape))
        return array([rng.expovariate(1.0) for _ in range(n)]).reshape(shape)

    def exponential(self, scale=1.0, size=None):
        shape = self._as_shape(size)
        rng = self._rng_ref()
        if shape is None:
            return float64(rng.expovariate(1.0 / scale))
        n = int(_prod(shape))
        return array([rng.expovariate(1.0 / scale) for _ in range(n)]).reshape(shape)

    def uniform(self, low=0.0, high=1.0, size=None):
        shape = self._as_shape(size)
        rng = self._rng_ref()
        if shape is None:
            return float64(rng.uniform(low, high))
        n = int(_prod(shape))
        return array([rng.uniform(low, high) for _ in range(n)]).reshape(shape)

    def randn(self, *args):
        return self.standard_normal(size=args)

    def randint(self, low, high=None, size=None, dtype=int):
        if high is None:
            low, high = 0, low
        shape = self._as_shape(size)
        rng = self._rng_ref()
        dt = _DT(dtype)
        if shape is None:
            return dt.type(rng.randrange(int(low), int(high)))
        n = int(_prod(shape))
        return array([rng.randrange(int(low), int(high)) for _ in range(n)],
                     dtype=dt).reshape(shape)

    def integers(self, low, high=None, size=None, dtype=int, endpoint=False):
        if high is None:
            low, high = 0, low
        if endpoint:
            high = int(high) + 1
        return self.randint(low, high, size=size, dtype=dtype)

    def random_integers(self, low, high=None, size=None):
        if high is None:
            low, high = 1, low
        return self.randint(low, int(high) + 1, size=size)

    def choice(self, a, size=None, replace=True, p=None):
        if isinstance(a, int):
            if a <= 0:
                raise ValueError("a must be greater than 0 unless no samples are taken")
            pool = list(range(a))
        else:
            pool = asarray(a)._values()
        rng = self._rng_ref()
        shape = self._as_shape(size)
        n = 1 if shape is None else int(_prod(shape))
        if not pool and n:
            raise ValueError("a cannot be empty unless no samples are taken")
        if not replace and n > len(pool):
            raise ValueError("Cannot take a larger sample than population when 'replace=False'")

        weights = None
        if p is not None:
            prob = asarray(p)
            if prob.ndim != 1 or len(prob) != len(pool):
                raise ValueError("a and p must have same size")
            weights = [_py_value(x) for x in prob._values()]
            if any((not isinstance(w, (int, float)) or
                    not math.isfinite(float(w)) or w < 0) for w in weights):
                raise ValueError("probabilities are not non-negative")
            total = float(sum(weights))
            if not math.isclose(total, 1.0, rel_tol=1e-7, abs_tol=1e-8):
                raise ValueError("probabilities do not sum to 1")

        if replace:
            if weights is None:
                vals = [rng.choice(pool) for _ in range(n)]
            else:
                vals = rng.choices(pool, weights=weights, k=n)
        elif weights is None:
            vals = rng.sample(pool, n)
        else:
            # Weighted sampling without replacement: draw once, then remove
            # the selected item and its probability from the population.
            remaining = list(pool)
            remaining_weights = list(weights)
            vals = []
            for _ in range(n):
                if not remaining or sum(remaining_weights) <= 0:
                    raise ValueError("Fewer non-zero entries in p than size")
                selected = rng.choices(range(len(remaining)),
                                       weights=remaining_weights, k=1)[0]
                vals.append(remaining.pop(selected))
                remaining_weights.pop(selected)

        if shape is None:
            return _scalar_from(vals[0], _infer_dtype(pool))
        return array(vals).reshape(shape)

    def permutation(self, x):
        if isinstance(x, int):
            vals = list(range(x))
            self._rng_ref().shuffle(vals)
            return array(vals, dtype='l')
        arr = asarray(x).copy()
        vals = arr._values()
        self._rng_ref().shuffle(vals)
        return array(vals, dtype=arr._dtype).reshape(arr._shape)

    def shuffle(self, x):
        arr = asarray(x)
        vals = arr._values()
        self._rng_ref().shuffle(vals)
        arr._assign(vals)

    def get_state(self, legacy=True):
        return ('MT19937', list(self._rng_ref().getstate()[1]), 624,
                self._rng_ref().getstate()[1][-1], 0.0)

    def set_state(self, state):
        if isinstance(state, tuple) and len(state) >= 2:
            self._rng_ref().setstate(
                (3, tuple(state[1]), None if len(state) < 4 else state[3]))

    def binomial(self, n, p, size=None):
        shape = self._as_shape(size)
        rng = self._rng_ref()
        vals = [sum(1 for _ in range(int(n)) if rng.random() < p)
                for _ in range(int(_prod(shape)) if shape else 1)]
        if shape is None:
            return int64(vals[0])
        return array(vals, dtype='l').reshape(shape)

    def poisson(self, lam=1.0, size=None):
        shape = self._as_shape(size)
        rng = self._rng_ref()
        vals = [self._poisson_once(rng, lam)
                for _ in range(int(_prod(shape)) if shape else 1)]
        if shape is None:
            return int64(vals[0])
        return array(vals, dtype='l').reshape(shape)

    @staticmethod
    def _poisson_once(rng, lam):
        if lam <= 0:
            return 0
        if lam < 30:
            L = math.exp(-lam)
            k, p = 0, 1.0
            while True:
                k += 1
                p *= rng.random()
                if p <= L:
                    return k - 1
        g = rng.gauss(0, 1) * math.sqrt(lam) + lam
        return max(0, int(round(g)))

    def gamma(self, shape, scale=1.0, size=None):
        return self._gamma_like('gamma', shape, scale, size)

    def standard_gamma(self, shape, size=None):
        return self._gamma_like('gamma', shape, 1.0, size)

    def _gamma_like(self, kind, shape, scale, size):
        shapes = self._as_shape(size)
        rng = self._rng_ref()

        def draw(a):
            if a < 1:
                return draw(a + 1) * rng.random() ** (1.0 / a)
            d = a - 1.0 / 3.0
            c = 1.0 / math.sqrt(9 * d)
            while True:
                x = rng.gauss(0, 1)
                v = (1 + c * x) ** 3
                if v <= 0:
                    continue
                u = rng.random()
                if u < 1 - 0.0331 * x ** 4 or \
                        math.log(u) < 0.5 * x * x + d * (1 - v + math.log(v)):
                    return d * v

        vals = [draw(shape) * scale
                for _ in range(int(_prod(shapes)) if shapes else 1)]
        if shapes is None:
            return float64(vals[0])
        return array(vals).reshape(shapes)

    def beta(self, a, b, size=None):
        shapes = self._as_shape(size)
        rng = self._rng_ref()
        vals = []
        for _ in range(int(_prod(shapes)) if shapes else 1):
            x = rng.gammavariate(a, 1.0)
            y = rng.gammavariate(b, 1.0)
            vals.append(x / (x + y) if (x + y) else 0.0)
        if shapes is None:
            return float64(vals[0])
        return array(vals).reshape(shapes)

    def chisquare(self, df, size=None):
        return self._gamma_like('gamma', df / 2.0, 2.0, size)

    def standard_cauchy(self, size=None):
        shapes = self._as_shape(size)
        rng = self._rng_ref()
        vals = [rng.gauss(0, 1) / rng.gauss(0, 1)
                for _ in range(int(_prod(shapes)) if shapes else 1)]
        if shapes is None:
            return float64(vals[0])
        return array(vals).reshape(shapes)

    def standard_t(self, df, size=None):
        shapes = self._as_shape(size)
        rng = self._rng_ref()
        vals = []
        for _ in range(int(_prod(shapes)) if shapes else 1):
            z = rng.gauss(0, 1)
            chi = sum(rng.gauss(0, 1) ** 2 for _ in range(int(df)))
            vals.append(z / math.sqrt(chi / df) if chi else float('inf'))
        if shapes is None:
            return float64(vals[0])
        return array(vals).reshape(shapes)

    def lognormal(self, mean=0.0, sigma=1.0, size=None):
        return exp(self.normal(mean, sigma, size))

    def laplace(self, loc=0.0, scale=1.0, size=None):
        shapes = self._as_shape(size)
        rng = self._rng_ref()

        def draw():
            u = rng.random() - 0.5
            return loc - scale * math.copysign(1.0, u) * math.log(1 - 2 * abs(u))

        vals = [draw() for _ in range(int(_prod(shapes)) if shapes else 1)]
        if shapes is None:
            return float64(vals[0])
        return array(vals).reshape(shapes)

    def logistic(self, loc=0.0, scale=1.0, size=None):
        shapes = self._as_shape(size)
        rng = self._rng_ref()
        vals = [loc + scale * math.log(rng.random() / (1 - rng.random()))
                for _ in range(int(_prod(shapes)) if shapes else 1)]
        if shapes is None:
            return float64(vals[0])
        return array(vals).reshape(shapes)

    def geometric(self, p, size=None):
        shapes = self._as_shape(size)
        rng = self._rng_ref()
        vals = []
        for _ in range(int(_prod(shapes)) if shapes else 1):
            count = 0
            while rng.random() > p:
                count += 1
            vals.append(count)
        if shapes is None:
            return int64(vals[0])
        return array(vals, dtype='l').reshape(shapes)

    def negative_binomial(self, n, p, size=None):
        shapes = self._as_shape(size)
        rng = self._rng_ref()
        vals = []
        for _ in range(int(_prod(shapes)) if shapes else 1):
            successes = 0
            failures = 0
            while successes < n:
                if rng.random() < p:
                    successes += 1
                else:
                    failures += 1
            vals.append(failures)
        if shapes is None:
            return int64(vals[0])
        return array(vals, dtype='l').reshape(shapes)

    def multinomial(self, n, pvals, size=None):
        p = [_py_value(v) for v in asarray(pvals)._values()]
        shapes = self._as_shape(size)
        counts = int(_prod(shapes)) if shapes else 1
        rows = []
        for _ in range(counts):
            draws = self.choice(len(p), size=n, p=p)._values()
            row = [sum(1 for d in draws if d == i) for i in range(len(p))]
            rows.extend(row)
        out = array(rows, dtype='l').reshape(tuple(shapes) + (len(p),)) if shapes \
            else array(rows, dtype='l')
        return out

    def dirichlet(self, alpha, size=None):
        a = [_py_value(v) for v in asarray(alpha)._values()]
        g = [self.standard_gamma(x) for x in a]
        total = sum(g)
        return array([float(x) / total for x in g])


class Generator(_DistributionMixin):
    def __init__(self, bit_generator):
        if isinstance(bit_generator, str):
            bit_generator = _BIT_GENERATORS[bit_generator]()
        if not isinstance(bit_generator, BitGenerator):
            bit_generator = MT19937(bit_generator)
        self._bit_generator = bit_generator
        self.bit_generator = bit_generator

    def _rng_ref(self):
        return self._bit_generator._rng

    def spawn(self, n_children):
        return [Generator(type(self._bit_generator)(self._bit_generator._rng.getrandbits(32)))
                for _ in range(n_children)]

    def __repr__(self):
        return 'Generator(%s)' % type(self._bit_generator).__name__


class RandomState(_DistributionMixin):
    def __init__(self, seed=None):
        self._rng = _pyrandom.Random()
        self.seed(seed)

    def _rng_ref(self):
        return self._rng

    def seed(self, seed=None):
        if isinstance(seed, (list, tuple)):
            seed = int(''.join(str(int(x) % 10 ** 6) for x in seed) or 0)
        if isinstance(seed, SeedSequence):
            seed = int.from_bytes(seed._entropy_bytes(), 'little')
        if isinstance(seed, ndarray):
            seed = int(sum(int(v) * 257 ** i for i, v in
                           enumerate(seed._values())))
        self._rng.seed(seed)

    def __getstate__(self):
        return self.get_state()

    def __setstate__(self, state):
        self.set_state(state)

    def __repr__(self):
        return 'RandomState(MT19937)'


_BIT_GENERATORS = {
    'MT19937': MT19937, 'PCG64': PCG64, 'PCG64DXSM': PCG64DXSM,
    'Philox': Philox, 'SFC64': SFC64,
}


def default_rng(seed=None):
    if isinstance(seed, Generator):
        return seed
    if isinstance(seed, BitGenerator):
        return Generator(seed)
    return Generator(PCG64(seed))


_global_random_state = RandomState()


def seed(seed=None):
    _global_random_state.seed(seed)


def get_state(legacy=True):
    return _global_random_state.get_state(legacy=legacy)


def set_state(state):
    _global_random_state.set_state(state)


def _bind_globals():
    for name in ('random', 'random_sample', 'ranf', 'sample', 'bytes', 'rand',
                 'randn', 'random_integers', 'randint', 'integers', 'uniform',
                 'normal', 'standard_normal', 'standard_exponential',
                 'exponential', 'choice', 'permutation', 'shuffle', 'binomial',
                 'poisson', 'gamma', 'beta', 'chisquare', 'standard_cauchy',
                 'standard_t', 'lognormal', 'laplace', 'logistic', 'geometric',
                 'negative_binomial', 'multinomial', 'dirichlet'):
        fn = getattr(_global_random_state, name)
        globals().setdefault(name, fn)
    globals().setdefault('randint', _global_random_state.randint)
    globals().setdefault('tomaxint', lambda size=None: _global_random_state.randint(
        0, 2 ** 31, size=size))


def _rand_int64(low, high, size, rng):
    return [rng.randrange(int(low), int(high)) for _ in range(int(size))]


def _rand_int32(low, high, size, rng):
    return _rand_int64(low, high, size, rng)


def _rand_uint64(low, high, size, rng):
    return _rand_int64(low, high, size, rng)


def _rand_uint32(low, high, size, rng):
    return _rand_int64(low, high, size, rng)


def _rand_bool(low, high, size, rng):
    return [bool(rng.getrandbits(1)) for _ in range(int(size))]


# ===========================================================================
# Section 12 -- typeinfo and the extension-module surfaces
# ===========================================================================
class _TypeInfo(tuple):
    """``(type, char, num, bits, alignment)`` -- NumPy's C ``typeinfo`` tuple."""

    __slots__ = ()

    def __new__(cls, type_, char, num, bits, alignment=None):
        if alignment is None:
            alignment = max(bits // 8, 1)
        return tuple.__new__(cls, (type_, char, num, bits, alignment))

    type = property(lambda self: self[0])
    char = property(lambda self: self[1])
    num = property(lambda self: self[2])
    bits = property(lambda self: self[3])
    alignment = property(lambda self: self[4])

    def __repr__(self):
        return "<TypeInfo type=%r char=%r num=%d bits=%d>" % (
            self.type, self.char, self.num, self.bits)


def _make_typeinfo():
    concrete = [
        ('bool', bool_, '?', 0, 8),
        ('byte', int8, 'b', 1, 8),
        ('ubyte', uint8, 'B', 2, 8),
        ('short', int16, 'h', 3, 16),
        ('ushort', uint16, 'H', 4, 16),
        ('int', int32, 'i', 5, 32),
        ('uint', uint32, 'I', 6, 32),
        ('long', int64, 'l', 7, 64),
        ('ulong', uint64, 'L', 8, 64),
        ('intp', int64, 'l', 7, 64),
        ('uintp', uint64, 'L', 8, 64),
        ('longlong', int64, 'q', 9, 64),
        ('ulonglong', uint64, 'Q', 10, 64),
        ('half', float16, 'e', 23, 16),
        ('float', float32, 'f', 11, 32),
        ('single', float32, 'f', 11, 32),
        ('double', float64, 'd', 12, 64),
        ('longdouble', float64, 'g', 13, 64),
        ('cfloat', complex64, 'F', 14, 64),
        ('csingle', complex64, 'F', 14, 64),
        ('cdouble', complex128, 'D', 15, 128),
        ('clongdouble', complex128, 'G', 16, 128),
        ('object', object_, 'O', 17, 0),
        ('string', bytes_, 'S', 18, 0),
        ('unicode', str_, 'U', 19, 0),
        ('void', void, 'V', 20, 0),
        ('datetime', datetime64, 'M', 21, 64),
        ('timedelta', timedelta64, 'm', 22, 64),
        ('bytes', bytes_, 'S', 18, 0),
    ]
    ti = {}
    for name, cls, char, num, bits in concrete:
        ti[name] = _TypeInfo(cls, char, num, bits)
    ti['generic'] = generic
    ti['number'] = number
    ti['integer'] = integer
    ti['signedinteger'] = signedinteger
    ti['unsignedinteger'] = unsignedinteger
    ti['inexact'] = inexact
    ti['floating'] = floating
    ti['complexfloating'] = complexfloating
    ti['flexible'] = flexible
    ti['character'] = character
    return ti


typeinfo = _make_typeinfo()


class _ArrayTestError(RuntimeError):
    pass


def _test_stub(name):
    def stub(*args, **kwargs):
        raise _ArrayTestError("%s is only available in NumPy's compiled test "
                              "build" % name)
    stub.__name__ = name
    return stub


_UMATH_TEST_ATTRS = {
    'inner1d': _test_stub('inner1d'),
    'matrix_multiply': _test_stub('matrix_multiply'),
    'matrix_multiply_signature': _test_stub('matrix_multiply_signature'),
    'inner1d_signature': _test_stub('inner1d_signature'),
    'test_signature': _test_stub('test_signature'),
    'cumsum': _test_stub('cumsum'),
    'trace': _test_stub('trace'),
}

_TEST_ATTRS = {
    'internal_overlap': _test_stub('internal_overlap'),
    'run_innerloop': _test_stub('run_innerloop'),
    'extint': _test_stub('extint'),
    'get_all_cast_information': _test_stub('get_all_cast_information'),
    '_test_neighborhood_iterator': _test_stub('_test_neighborhood_iterator'),
    'format_float_short': format_float_positional,
    'create_from_time_type': _test_stub('create_from_time_type'),
    'pydtype_to_intp': _test_stub('pydtype_to_intp'),
    'get_dtype_from_void': _test_stub('get_dtype_from_void'),
    'is_broadcastable': lambda a, b: result_type(*([a, b])),
    'check_fill_value': _test_stub('check_fill_value'),
}

_SIMD_ATTRS = {
    'baseline': ['SSE', 'SSE2'],
    'targets': [],
    'clear_floatstatus': lambda: None,
    'get_floatstatus': lambda: 0,
    'clearcache': lambda: None,
    'clear_floatstatus_barrier': lambda ptr: None,
    'get_floatstatus_barrier': lambda ptr: 0,
}

_POCKETFFT_ATTRS = {'execute': _fft_execute}


class LapackError(Exception):
    pass


def _lapack_stub(name):
    def stub(*args, **kwargs):
        raise LapackError("lapack_lite.%s is not available in the pure-python "
                          "shim" % name)
    stub.__name__ = name
    return stub


_LAPACK_NAMES = ['dgesv', 'zgesv', 'dgesdd', 'zgesdd', 'dgelsd', 'zgelsd',
                 'dgetrf', 'zgetrf', 'dpotrf', 'zpotrf', 'dgeqrf', 'zgeqrf',
                 'dorgqr', 'zungqr', 'dgeev', 'zgeev', 'dsyevd', 'zheevd',
                 'sgesv', 'cgesv', 'sgetrf', 'cgetrf', 'spotrf', 'cpotrf']
_LAPACK_ATTRS = {'LapackError': LapackError, 'lapack_lite': None}
for _name in _LAPACK_NAMES:
    _LAPACK_ATTRS[_name] = _lapack_stub(_name)

_UMATH_LINALG_ATTRS = {
    '_ilp64': False,
    'solve1': _gufunc('solve1', _solve1),
    'solve': _gufunc('solve', _solve),
    'inv': _gufunc('inv', _inv),
    'det': _gufunc('det', _det),
    'slogdet': _gufunc('slogdet', _slogdet),
    'cholesky_lo': _gufunc('cholesky_lo', _cholesky_lo),
    'cholesky_up': _gufunc('cholesky_up', _cholesky_up),
    'qr_r_raw_m': _gufunc('qr_r_raw_m', _qr_raw_m),
    'qr_r_raw_n': _gufunc('qr_r_raw_n', _qr_raw_n),
    'qr_complete': _gufunc('qr_complete', _qr_complete),
    'qr_reduced': _gufunc('qr_reduced', _qr_reduced),
    'eigvals': _gufunc('eigvals', _eigvals),
    'eigvalsh_lo': _gufunc('eigvalsh_lo', _eigvalsh_lo),
    'eigvalsh_up': _gufunc('eigvalsh_up', _eigvalsh_up),
    'eig': _gufunc('eig', _eig),
    'eigh_lo': _gufunc('eigh_lo', _eigh_lo),
    'eigh_up': _gufunc('eigh_up', _eigh_up),
    'svd_m_f': _gufunc('svd_m_f', _svd_m_f),
    'svd_n_f': _gufunc('svd_n_f', _svd_n_f),
    'svd_m_s': _gufunc('svd_m_s', _svd_m_s),
    'svd_n_s': _gufunc('svd_n_s', _svd_n_s),
    'svd_m': _gufunc('svd_m', _svd_m),
    'svd_n': _gufunc('svd_n', _svd_n),
    'lstsq_m': _gufunc('lstsq_m', _lstsq_m),
    'lstsq_n': _gufunc('lstsq_n', _lstsq_n),
}

#: names that NumPy 1.26.4's Python layer pulls out of _multiarray_umath
_MUA_NAMES = [
    'ndarray', 'dtype', 'ufunc', 'generic', 'number', 'integer',
    'signedinteger', 'unsignedinteger', 'inexact', 'floating',
    'complexfloating', 'flexible', 'character', 'bool_', 'int8', 'int16',
    'int32', 'int64', 'uint8', 'uint16', 'uint32', 'uint64', 'byte', 'ubyte',
    'short', 'ushort', 'intc', 'uintc', 'int_', 'uint', 'intp', 'uintp',
    'longlong', 'ulonglong', 'half', 'single', 'double', 'longdouble',
    'float16', 'float32', 'float64', 'csingle', 'cdouble', 'clongdouble',
    'complex64', 'complex128', 'bytes_', 'string_', 'str_', 'unicode_',
    'object_', 'void', 'datetime64', 'timedelta64',
    'array', 'asarray', 'asanyarray', 'ascontiguousarray', 'asfortranarray',
    'copy', 'empty', 'empty_like', 'zeros', 'zeros_like', 'ones', 'ones_like',
    'full', 'full_like', 'arange', 'linspace', 'identity', 'fromiter',
    'frombuffer', 'fromstring', 'fromfile', 'from_dlpack', 'frompyfunc',
    'where', 'nonzero', 'argwhere', 'count_nonzero', 'bincount',
    'concatenate', 'stack', 'vstack', 'hstack', 'dstack', 'column_stack',
    'split', 'array_split', 'repeat', 'take', 'put', 'putmask', 'copyto',
    'fill_diagonal', 'diagonal', 'trace', 'dot', 'vdot', 'inner', 'outer',
    'matmul', 'einsum', 'c_einsum', 'correlate', 'correlate2', 'convolve',
    'interp', 'interp_complex', 'packbits', 'unpackbits', 'ravel_multi_index',
    'unravel_index', 'normalize_axis_index', 'shares_memory',
    'may_share_memory', 'scalar', 'typeinfo', 'broadcast', 'nditer',
    'nested_iters', 'flatiter', 'flagsobj', 'newaxis', 'e', 'pi',
    'euler_gamma', 'inf', 'Inf', 'Infinity', 'PINF', 'NINF', 'NaN', 'nan',
    'NAN', 'PZERO', 'NZERO', 'ERR_CALL', 'ERR_DEFAULT', 'ERR_IGNORE',
    'ERR_LOG', 'ERR_PRINT', 'ERR_RAISE', 'ERR_WARN', 'FLOATING_POINT_SUPPORT',
    'FPE_DIVIDEBYZERO', 'FPE_INVALID', 'FPE_OVERFLOW', 'FPE_UNDERFLOW',
    'SHIFT_DIVIDEBYZERO', 'SHIFT_INVALID', 'SHIFT_OVERFLOW',
    'SHIFT_UNDERFLOW', 'UFUNC_BUFSIZE_DEFAULT', 'UFUNC_PYVALS_NAME',
    'ALLOW_THREADS', 'BUFSIZE', 'CLIP', 'WRAP', 'RAISE', 'MAXDIMS',
    'MAY_SHARE_BOUNDS', 'MAY_SHARE_EXACT', 'DATETIMEUNITS', 'LIST_PICKLE',
    'ITEM_HASOBJECT', 'ITEM_IS_POINTER', 'NEEDS_INIT', 'NEEDS_PYAPI',
    'USE_GETITEM', 'USE_SETITEM', 'tracemalloc_domain', 'typeinfo',
    'add_docstring', 'add_newdoc_ufunc', 'compare_chararrays',
    'fastCopyAndTranspose', 'format_longfloat', 'dragon4_positional',
    'dragon4_scientific', 'format_float_positional',
    'format_float_scientific', 'get_handler_name', 'get_handler_version',
    'geterrobj', 'seterrobj', 'set_numeric_ops', 'set_string_function',
    'set_typeDict', 'set_datetimeparse_function', 'set_legacy_print_mode',
    'datetime_as_string', 'datetime_data', 'busdaycalendar', 'is_busday',
    'busday_offset', 'busday_count', 'can_cast', 'min_scalar_type',
    'promote_types', 'result_type', 'sort', 'argsort', 'lexsort',
    'searchsorted', 'argpartition', 'partition', 'cumsum', 'cumprod', 'mean',
    'var', 'std', 'ptp', 'average', 'median', 'clip', 'round', 'around',
    'fix', 'result_type', '_ArrayFunctionDispatcher', '_flagdict',
    '_monotonicity', '_ones_like', '_UFUNC_API', '_ARRAY_API',
    '_get_ndarray_c_version', '_get_madvise_hugepage',
    '_set_madvise_hugepage', '_get_promotion_state', '_set_promotion_state',
    '_using_numpy2_behavior', '_set_numpy_warn_if_no_mem_policy',
    '_reload_guard', '_place', '_vec_string', '_reconstruct',
    '_load_from_filelike', '_add_newdoc_ufunc', 'vectorize',
    'broadcast_shapes', 'broadcast_arrays', '__cpu_features__',
    '__cpu_baseline__', '__cpu_dispatch__', 'ndim', 'fromfunction',
    '_get_implementing_args', '_set_implementing_args',
]

_MULTIARRAY_UMATH_ATTRS = {}
for _name in _MUA_NAMES:
    if _name in globals():
        _MULTIARRAY_UMATH_ATTRS[_name] = globals()[_name]


def _get_implementing_args(relevant_args):
    return []


def _set_implementing_args(*args, **kwargs):
    return None


def ndim(a):
    return asarray(a).ndim


def shape(a):
    return asarray(a)._shape


def fromfunction(function, shape, *, dtype=float, like=None, **kwargs):
    shape = tuple(shape)
    args = [arange(n).reshape((1,) * i + (n,) + (1,) * (len(shape) - i - 1))
            for i, n in enumerate(shape)]
    return asarray(function(*args, **kwargs), dtype=dtype)


def isscalar(element):
    return isinstance(element, (generic, bool, int, float, complex, str, bytes))


_MULTIARRAY_UMATH_ATTRS.update({
    'ndim': ndim, 'shape': shape, 'fromfunction': fromfunction,
    'isscalar': isscalar, '_get_implementing_args': _get_implementing_args,
    '_set_implementing_args': _set_implementing_args,
})
_MULTIARRAY_UMATH_ATTRS.update(_UFUNCS)


# ===========================================================================
# Section 13 -- install()
# ===========================================================================
_RANDOM_MODULES = {
    'numpy.random._common': {},
    'numpy.random._bounded_integers': {
        '_rand_int64': _rand_int64, '_rand_int32': _rand_int32,
        '_rand_uint64': _rand_uint64, '_rand_uint32': _rand_uint32,
        '_rand_bool': _rand_bool,
    },
    'numpy.random._generator': {
        'Generator': Generator, 'default_rng': default_rng,
        '_shape_from_size': lambda size: size,
    },
    'numpy.random.bit_generator': {
        'BitGenerator': BitGenerator, 'SeedSequence': SeedSequence,
    },
    'numpy.random._mt19937': {'MT19937': MT19937},
    'numpy.random._pcg64': {'PCG64': PCG64, 'PCG64DXSM': PCG64DXSM},
    'numpy.random._philox': {'Philox': Philox},
    'numpy.random._sfc64': {'SFC64': SFC64},
}

def _module_fallback(name):
    """Module ``__getattr__`` so ``add_newdoc`` can probe test-only names."""
    module = sys.modules.get(name)

    def __getattr__(attr):
        return _DocPlaceholder(attr, module)
    return __getattr__


class _NumpyPackageHook:
    """After ``numpy.linalg`` loads, expose its private shim submodules."""

    _targets = {
        'numpy.linalg': ('_umath_linalg', 'lapack_lite'),
        'numpy.random': ('_common', '_bounded_integers', '_generator',
                         '_mt19937', '_pcg64', '_philox', '_sfc64',
                         'bit_generator', 'mtrand'),
    }

    def find_spec(self, fullname, path=None, target=None):
        extras = self._targets.get(fullname)
        if extras is None:
            return None
        import importlib.machinery
        spec = importlib.machinery.PathFinder.find_spec(fullname, path)
        if spec is None or spec.loader is None:
            return None
        inner = spec.loader
        hook = self

        class _Loader:
            def create_module(self, spec_):
                return inner.create_module(spec_)

            def exec_module(self, module):
                inner.exec_module(module)
                for name in extras:
                    sub = _SHIM_MODULES.get('%s.%s' % (fullname, name))
                    if sub is not None:
                        try:
                            setattr(module, name, sub)
                        except (AttributeError, TypeError):
                            pass

        spec.loader = _Loader()
        return spec


_installed = False


def install(also_legacy_core=True):
    """Register every shim module in ``sys.modules`` (idempotent)."""
    global _installed
    if not _installed:
        _install_scalar_types()
        _install_ufuncs()
        _MULTIARRAY_UMATH_ATTRS.update(_UFUNCS)
        _installed = True
    if not any(isinstance(f, _NumpyPackageHook) for f in sys.meta_path):
        sys.meta_path.insert(0, _NumpyPackageHook())
    _make_module('numpy.core._multiarray_umath', **_MULTIARRAY_UMATH_ATTRS)
    _make_module('numpy.core._multiarray_tests', **_TEST_ATTRS)
    _make_module('numpy.core._operand_flag_tests', **_TEST_ATTRS)
    _make_module('numpy.core._rational_tests', **_TEST_ATTRS)
    _make_module('numpy.core._struct_ufunc_tests', **_TEST_ATTRS)
    for _name in ('numpy.core._multiarray_tests',
                  'numpy.core._operand_flag_tests',
                  'numpy.core._rational_tests',
                  'numpy.core._struct_ufunc_tests',
                  'numpy.core._umath_tests'):
        _make_module(_name, __getattr__=_module_fallback(_name))
    _make_module('numpy.core._simd', **_SIMD_ATTRS)
    _make_module('numpy.fft._pocketfft_internal', **_POCKETFFT_ATTRS)
    _make_module('numpy.linalg._umath_linalg', **_UMATH_LINALG_ATTRS)
    sys.modules['numpy.linalg._umath_linalg'] = sys.modules[
        'numpy.linalg._umath_linalg']
    _make_module('numpy.linalg.lapack_lite', **_LAPACK_ATTRS)
    for name, attrs in _RANDOM_MODULES.items():
        _make_module(name, **attrs)
    mtrand_attrs = {'RandomState': RandomState, 'seed': seed,
                    'get_state': get_state, 'set_state': set_state,
                    'Generator': Generator, 'default_rng': default_rng}
    for name in dir(_global_random_state):
        if name.startswith('_'):
            continue
        attr = getattr(_global_random_state, name)
        if callable(attr):
            mtrand_attrs.setdefault(name, attr)
    for name in ('random', 'random_sample', 'ranf', 'sample', 'bytes', 'rand',
                 'randn', 'random_integers', 'randint', 'integers', 'uniform',
                 'normal', 'standard_normal', 'standard_exponential',
                 'exponential', 'choice', 'permutation', 'shuffle', 'binomial',
                 'poisson', 'gamma', 'beta', 'chisquare', 'standard_cauchy',
                 'standard_t', 'lognormal', 'laplace', 'logistic', 'geometric',
                 'negative_binomial', 'multinomial', 'dirichlet'):
        mtrand_attrs[name] = getattr(_global_random_state, name)
    mtrand_attrs['tomaxint'] = lambda size=None: _global_random_state.randint(
        0, 2 ** 31, size=size)
    mtrand_attrs['__all__'] = sorted(mtrand_attrs)
    _make_module('numpy.random.mtrand', **mtrand_attrs)
    return True


for _cls in (dtype, ndarray, generic, number, integer, signedinteger,
             unsignedinteger, inexact, floating, complexfloating, flexible,
             character, bool_, bytes_, str_, void, object_, datetime64,
             timedelta64, ufunc, broadcast, nditer, flatiter, flagsobj):
    _cls.__module__ = 'numpy'

install()
