"""
scipy_shim_full.py
==================
Pure-Python replacement for scipy + runtime patches for numpy shim compatibility.
Does NOT import scipy at all. Drop alongside _numpy_binary_shims.py.

Load order:
    import _numpy_binary_shims
    import scipy_shim_full
    # ... import pybrain3 ...
    import scipy_shim_full   # second pass — flushes shims into pybrain3 namespaces
"""
import sys
import types
import math
import cmath
import operator as _op
import itertools

# ── guard: only run full init once, but always do namespace flush ──────────
_INITIALIZED = '_scipy_shim_initialized' in sys.modules

# ── grab the numpy shim ────────────────────────────────────────────────────
import _numpy_binary_shims as _ns
import numpy as _np

# Compatibility bridge for the current NumPy pure-Python shim.
# This SciPy shim historically expected ndarray._data and a no-argument
# ndarray.__new__; NumPy 1.26.4 shim stores values in _flat and requires shape.
_ns.iinfo = getattr(_ns, 'iinfo', _np.iinfo)
_ns.finfo = getattr(_ns, 'finfo', _np.finfo)

# Alias the storage name expected by this SciPy shim without copying data.
_ns.ndarray._data = property(
    lambda self: self._flat,
    lambda self, value: setattr(self, '_flat', value),
)

# Preserve the NumPy constructor while allowing the old shim's no-argument
# allocation idiom. The caller subsequently fills shape/storage attributes.
_original_ndarray_new = _ns.ndarray.__new__
def _scipy_compatible_ndarray_new(cls, shape=(), dtype=_ns.float64,
                                 buffer=None, offset=0, strides=None,
                                 order=None):
    return _original_ndarray_new(
        cls, shape, dtype, buffer, offset, strides, order
    )
_ns.ndarray.__new__ = staticmethod(_scipy_compatible_ndarray_new)

# ===========================================================================
# SECTION 0 — helpers
# ===========================================================================
def _mod(name):
    """Create (or return existing) a stub module and wire it into parent."""
    m = sys.modules.get(name)
    if m is not None:
        return m
    m = types.ModuleType(name)
    m.__package__ = '.'.join(name.split('.')[:-1]) or name
    m.__spec__    = None
    m.__file__    = '<scipy_shim_full>'
    sys.modules[name] = m
    parts = name.split('.')
    if len(parts) > 1:
        parent = sys.modules.get('.'.join(parts[:-1]))
        if parent is not None:
            try:
                setattr(parent, parts[-1], m)
            except (AttributeError, TypeError):
                pass
    return m

def _arr(x):
    return x if isinstance(x, _ns.ndarray) else _ns.array(x)

# ===========================================================================
# SECTION 1 — numpy missing aliases (removed in numpy 2.x)
# ===========================================================================
_removed_aliases = {
    'string'  : _ns.bytes_,
    'unicode' : _ns.str_,
    'object'  : object,
    'bool'    : _ns.bool_,
    'int'     : _ns.int64,
    'float'   : _ns.float64,
    'complex' : _ns.complex128,
    'typeDict': getattr(_ns, 'typeDict', {}),
    'VisibleDeprecationWarning': DeprecationWarning,
}
for _k, _v in _removed_aliases.items():
    if not hasattr(_np, _k):
        try:
            setattr(_np, _k, _v)
        except (AttributeError, TypeError):
            pass

# inject shim iinfo/finfo into numpy so numpy.ma etc. use ours
_np.iinfo   = _ns.iinfo
_np.finfo   = _ns.finfo
_np.dtype   = _ns.dtype
_np.ndarray = _ns.ndarray

# patch getlimits so numpy internals also use our iinfo
for _glname in ('numpy._core.getlimits', 'numpy.core.getlimits'):
    _glm = sys.modules.get(_glname)
    if _glm:
        _glm.iinfo = _ns.iinfo
        _glm.finfo = _ns.finfo

# stub numpy.ma before it can load (avoids C-capsule chain)
_ma = _mod('numpy.ma')
_ma.masked        = None
_ma.masked_array  = _ns.ndarray
_ma.MaskedArray   = _ns.ndarray
_ma.is_masked     = lambda x: False
_ma.nomask        = False
_ma.getdata       = lambda x, subok=True: x
_ma.make_mask_none= lambda shape: _ns.zeros(shape, dtype='?')
_np.ma            = _ma

# patch issubdtype
_INT_CHARS    = frozenset('bihilqBHILQ?')
_FLOAT_CHARS  = frozenset('efdg')
_COMPLEX_CHARS= frozenset('FDG')

def _issubdtype_shim(arg1, arg2):
    """Small dtype-kind based implementation for the supported shim types."""
    abstract = {
        _ns.generic: 'generic',
        _ns.number: 'number',
        _ns.integer: 'integer',
        _ns.signedinteger: 'signedinteger',
        _ns.unsignedinteger: 'unsignedinteger',
        _ns.inexact: 'inexact',
        _ns.floating: 'floating',
        _ns.complexfloating: 'complexfloating',
        _ns.flexible: 'flexible',
        _ns.character: 'character',
    }
    if isinstance(arg1, type) and isinstance(arg2, type):
        try:
            if issubclass(arg1, arg2):
                return True
        except TypeError:
            pass
    target = abstract.get(arg2) if isinstance(arg2, type) else None
    try:
        dt = arg1 if isinstance(arg1, _ns.dtype) else _ns.dtype(arg1)
        kind = dt.kind
    except Exception:
        return False
    kinds = {
        'generic': set('biufcSUVmM'),
        'number': set('biufc'),
        'integer': set('biu'),
        'signedinteger': set('i'),
        'unsignedinteger': set('u'),
        'inexact': set('fc'),
        'floating': set('f'),
        'complexfloating': set('c'),
        'flexible': set('SUV'),
        'character': set('SU'),
    }
    if target is not None:
        return kind in kinds[target]
    try:
        other = arg2 if isinstance(arg2, _ns.dtype) else _ns.dtype(arg2)
        return kind == other.kind
    except Exception:
        return False

_np.issubdtype = _issubdtype_shim
for _nm in ('numpy._core.numerictypes','numpy.core.numerictypes','numpy._core','numpy.core'):
    _m2 = sys.modules.get(_nm)
    if _m2: setattr(_m2, 'issubdtype', _issubdtype_shim)

# ===========================================================================
# SECTION 2 — scipy top-level stub
# ===========================================================================
_sp = _mod('scipy')
_sp.__version__ = '1.15.1-shim'

# Everything pybrain3 imports from scipy at the top level is numpy
_scipy_np_exports = [
    'array','asarray','zeros','ones','eye','diag','reshape','resize',
    'ravel','r_','c_','mgrid','arange','linspace','where','sort',
    'dot','outer','inner','matmul','vdot',
    'sum','prod','mean','var','std','cumsum','cumprod','diff',
    'argmax','argmin','argsort','nonzero','unique','searchsorted',
    'concatenate','stack','hstack','vstack','split',
    'exp','log','log10','log2','sqrt','power','absolute','sign',
    'sin','cos','tan','arcsin','arccos','arctan','arctan2',
    'sinh','cosh','tanh','arcsinh','arccosh','arctanh',
    'floor','ceil','round','clip','mod',
    'isnan','isinf','isfinite','isscalar','isreal','iscomplex',
    'ndarray','dtype','iinfo','finfo',
    'tile','repeat','pad','roll','flip',
    'cross','kron','tensordot','einsum',
    'pi','e','inf','nan','PINF','NINF','NAN',
    'bool_','int8','int16','int32','int64','uint8','uint16','uint32','uint64',
    'float16','float32','float64','complex64','complex128',
    'zeros_like','ones_like','empty','empty_like','full','full_like',
    'size','shape','ndim','itemsize',
    'asmatrix','matrix',
]

for _name in _scipy_np_exports:
    val = getattr(_np, _name, None) or getattr(_ns, _name, None)
    if val is not None:
        setattr(_sp, _name, val)

# Extra scipy-specific names
_sp.mat    = _np.asmatrix
_sp.rand   = _np.random.rand
_sp.randn  = _np.random.randn
_sp.random = _np.random
_sp.product= _np.prod
_sp.cov    = _np.cov if hasattr(_np, 'cov') else lambda m, **kw: _np.array([[1.]])
_sp.r_     = _np.r_
_sp.c_     = _np.c_
_sp.mgrid  = _np.mgrid
_sp.ogrid  = _np.ogrid
_sp.s_     = _np.s_ if hasattr(_np, 's_') else _np.r_

# ===========================================================================
# SECTION 3 — scipy.linalg stub
# ===========================================================================
def _to_list(x):
    """Convert a shim array to nested Python lists, respecting views."""
    if isinstance(x, _ns.ndarray):
        vals = x._values()
        if x.ndim == 0:
            return vals[0] if vals else 0
        if x.ndim == 1:
            return list(vals)
        if x.ndim == 2:
            rows, cols = x.shape
            return [list(vals[i * cols:(i + 1) * cols]) for i in range(rows)]
        raise ValueError('scipy.linalg shim supports at most 2-D inputs')
    if isinstance(x, (list, tuple)):
        return [list(r) if isinstance(r, (list, tuple)) else r for r in x]
    return x


def _from_list(values):
    """Build a shim ndarray while preserving vector versus matrix shape."""
    return _ns.array(values)

def _eye_l(n):
    return [[1. if i==j else 0. for j in range(n)] for i in range(n)]

def _inv_l(M):
    n = len(M)
    A = [r[:] for r in M]; I = _eye_l(n)
    for col in range(n):
        piv = max(range(col,n), key=lambda r: abs(A[r][col]))
        A[col],A[piv]=A[piv],A[col]; I[col],I[piv]=I[piv],I[col]
        p = A[col][col]
        A[col]=[v/p for v in A[col]]; I[col]=[v/p for v in I[col]]
        for row in range(n):
            if row==col: continue
            f=A[row][col]
            A[row]=[A[row][j]-f*A[col][j] for j in range(n)]
            I[row]=[I[row][j]-f*I[col][j] for j in range(n)]
    return I

def linalg_inv(x):     return _from_list(_inv_l(_to_list(x)))

def linalg_det(x):
    L=_to_list(x); n=len(L); A=[r[:] for r in L]; s=1
    for col in range(n):
        piv=max(range(col,n),key=lambda r:abs(A[r][col]))
        if piv!=col: A[col],A[piv]=A[piv],A[col]; s=-s
        if abs(A[col][col])<1e-15: return 0.
        for row in range(col+1,n):
            f=A[row][col]/A[col][col]
            A[row]=[A[row][j]-f*A[col][j] for j in range(n)]
    prod = 1
    for i in range(n):
        prod *= A[i][i]
    return s * prod

def linalg_solve(A, b):
    AL = _to_list(A)
    b_is_vector = isinstance(b, _ns.ndarray) and b.ndim == 1
    bL0 = _to_list(b)
    bL = [[v] for v in bL0] if b_is_vector else bL0
    n = len(AL)
    if n == 0 or any(len(row) != n for row in AL):
        raise ValueError('solve requires a non-empty square matrix')
    if len(bL) != n:
        raise ValueError('incompatible dimensions for solve')
    nb = len(bL[0])
    M = [list(AL[i]) + list(bL[i]) for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-15:
            raise ValueError('singular matrix')
        M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        M[col] = [v / p for v in M[col]]
        for row in range(n):
            if row == col:
                continue
            f = M[row][col]
            M[row] = [M[row][j] - f * M[col][j]
                      for j in range(n + nb)]
    result = [[M[i][n + k] for k in range(nb)] for i in range(n)]
    return _ns.array([r[0] for r in result]) if b_is_vector else _from_list(result)

def linalg_svd(x, full_matrices=True, **kw):
    L=_to_list(x); r,c=len(L),len(L[0]); k=min(r,c)
    U  = _from_list(_eye_l(r))
    S  = _ns.zeros(k)
    Vh = _from_list(_eye_l(c) if full_matrices else [_eye_l(c)[i] for i in range(k)])
    return U, S, Vh

def linalg_eig(x):
    L=_to_list(x); a,b,c,d=L[0][0],L[0][1],L[1][0],L[1][1]
    tr=a+d; sq=math.sqrt(max(0,tr**2-4*(a*d-b*c)))
    return (_ns.array([(tr+sq)/2,(tr-sq)/2]),
            _from_list([[1.,1.],[0.,0.]]))

def linalg_cholesky(x):
    L=_to_list(x); n=len(L); C=[[0.]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            s=sum(C[i][k]*C[j][k] for k in range(j))
            C[i][j]=(math.sqrt(max(0,L[i][i]-s)) if i==j
                     else (L[i][j]-s)/C[j][j])
    return _from_list(C)

def linalg_pinv(x, **kw):  return linalg_inv(x)
def linalg_norm(x, **kw):
    flat = x._values() if isinstance(x, _ns.ndarray) else [v for row in x for v in row]
    return math.sqrt(sum(abs(v)**2 for v in flat))
def linalg_orth(x): return x

sl = _mod('scipy.linalg')
sl.inv=linalg_inv; sl.det=linalg_det; sl.solve=linalg_solve
sl.svd=linalg_svd; sl.eig=linalg_eig; sl.cholesky=linalg_cholesky
sl.pinv=linalg_pinv; sl.pinv2=linalg_pinv; sl.norm=linalg_norm
sl.orth=linalg_orth

# ===========================================================================
# SECTION 4 — scipy.ndimage stub
# ===========================================================================
def ndimage_minimum_position(arr):
    flat=list(arr._values()) if isinstance(arr,_ns.ndarray) else list(arr)
    idx=flat.index(min(flat))
    if isinstance(arr,_ns.ndarray) and arr.ndim==2:
        return (idx//arr.shape[1], idx%arr.shape[1])
    return (idx,)

snd = _mod('scipy.ndimage')
snd.minimum_position = ndimage_minimum_position

# ===========================================================================
# SECTION 5 — scipy.optimize stub
# ===========================================================================
def optimize_fmin(func, x0, *args, **kw):
    x = list(x0) if hasattr(x0,'__iter__') else [x0]
    best=x[:]; best_f=func(best); step=0.05
    for _ in range(kw.get('maxiter',500)):
        for i in range(len(x)):
            t=best[:]; t[i]+=step; f=func(t)
            if f<best_f: best,best_f,step=t[:],f,step*1.05
            else: step*=0.95
    return _ns.array(best)

so = _mod('scipy.optimize')
so.fmin = optimize_fmin

# ===========================================================================
# SECTION 6 — scipy.stats stub
# ===========================================================================
class _NormDist:
    def pdf(self,x,loc=0,scale=1):
        z=(x-loc)/scale
        return math.exp(-0.5*z*z)/(scale*math.sqrt(2*math.pi))
    def cdf(self,x,loc=0,scale=1):
        return 0.5*(1+math.erf((x-loc)/(scale*math.sqrt(2))))
    def ppf(self,p,loc=0,scale=1):
        if p<=0: return float('-inf')
        if p>=1: return float('inf')
        c=math.sqrt(-2*math.log(min(p,1-p)))
        t=c-(2.515517+0.802853*c+0.010328*c**2)/(1+1.432788*c+0.189269*c**2+0.001308*c**3)
        return loc+scale*(t if p<0.5 else -t)

ss = _mod('scipy.stats')
ss.norm = _NormDist()

# ===========================================================================
# SECTION 7 — scipy.cluster.vq stub
# ===========================================================================
def _kmeans2(data, k, **kw):
    import random as _rnd
    pts=(_to_list(data) if isinstance(data,_ns.ndarray) else data)
    n,d=len(pts),len(pts[0])
    centres=[pts[_rnd.randint(0,n-1)][:] for _ in range(k)]
    labels=[0]*n
    for _ in range(10):
        for i,p in enumerate(pts):
            labels[i]=min(range(k),key=lambda c:sum((p[j]-centres[c][j])**2 for j in range(d)))
        for c in range(k):
            mem=[pts[i] for i in range(n) if labels[i]==c]
            if mem: centres[c]=[sum(m[j] for m in mem)/len(mem) for j in range(d)]
    return _ns.array(centres),_ns.array(labels)

scv = _mod('scipy.cluster')
scvq= _mod('scipy.cluster.vq')
scvq.kmeans2 = _kmeans2

# Also pre-stub submodules that scipy's __init__ would otherwise try to load
for _sub in ['scipy._lib','scipy._lib._array_api',
             'scipy._lib.array_api_compat',
             'scipy._lib.array_api_compat.numpy',
             'scipy.ndimage._support_alternative_backends',
             'scipy.special','scipy.integrate','scipy.interpolate',
             'scipy.signal','scipy.sparse','scipy.spatial','scipy.io',
             'scipy.misc','scipy.fft']:
    _mod(_sub)

# ===========================================================================
# SECTION 8 — ndarray compatibility policy
# ===========================================================================
# The current NumPy shim already implements view-aware indexing, slicing,
# iteration, arithmetic, broadcasting, transpose, and array constructors.
# The older SciPy-side monkey patches for those methods were written against
# a different ndarray layout and regress multidimensional slices/broadcasting.
# The only required storage/constructor adapters are installed above.

# ===========================================================================
# SECTION 9 — flush shim functions into already-imported pybrain3 modules
# ===========================================================================
def _flush_pybrain3():
    _to_inject = {
        'exp':_np.exp,'log':_np.log,'log10':_np.log10,
        'sqrt':_np.sqrt,'tanh':_np.tanh,'sin':_np.sin,
        'cos':_np.cos,'tan':_np.tan,'floor':_np.floor,
        'dot':_np.dot,'outer':_np.outer,'reshape':_np.reshape,
        'resize':_np.resize,'empty_like':_np.empty_like,
        'zeros_like':_np.zeros_like,
    }
    for _mname,_m in list(sys.modules.items()):
        if not _mname.startswith('pybrain3'): continue
        _d=getattr(_m,'__dict__',{})
        for _n,_v in _to_inject.items():
            if _n in _d: _d[_n]=_v

_flush_pybrain3()

# ── __import__ hook: auto-patch every pybrain3 module on load ─────────────

_flush_pybrain3()

# ── builtins.__import__ hook: patch every pybrain3 module on load ──────────
import builtins as _builtins
_REAL_IMPORT_ATTR = '_scipy_shim_full_original_import'
if not hasattr(_builtins, _REAL_IMPORT_ATTR):
    setattr(_builtins, _REAL_IMPORT_ATTR, _builtins.__import__)
_real_builtin_import = getattr(_builtins, _REAL_IMPORT_ATTR)

_INJECT = {
    'exp':_np.exp,'log':_np.log,'log10':_np.log10,
    'sqrt':_np.sqrt,'tanh':_np.tanh,'sin':_np.sin,
    'cos':_np.cos,'tan':_np.tan,'floor':_np.floor,
    'dot':_np.dot,'outer':_np.outer,'reshape':_np.reshape,
    'resize':_np.resize,'empty_like':_np.empty_like,
    'zeros_like':_np.zeros_like,
}

def _shim_import(name, globals=None, locals=None, fromlist=(), level=0):
    mod = _real_builtin_import(name, globals, locals, fromlist, level)
    pkg = (name or '').split('.')[0]
    caller = (globals or {}).get('__package__') or (globals or {}).get('__name__') or ''
    if pkg == 'pybrain3' or caller.startswith('pybrain3'):
        for target in ([mod] + [getattr(mod, f, None) for f in (fromlist or [])]):
            if target is None: continue
            d = getattr(target, '__dict__', None)
            if d is None: continue
            for k, v in _INJECT.items():
                if k in d:
                    try: d[k] = v
                    except TypeError: pass
    return mod

_builtins.__import__ = _shim_import

sys.modules['_scipy_shim_initialized'] = types.ModuleType('_scipy_shim_initialized')
print("scipy_shim_full loaded OK (no scipy dependency)")
