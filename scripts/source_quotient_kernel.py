"""Optional C++ implementation of the exact packed quotient/row operations.

The Python implementation in compute_even_quotient.py is the reference.
A C++17 compiler (CXX or g++) is required only when this module is selected.
The shared library is generated under build/native and is never tracked.
The arithmetic accepts primes below 2**31, with all residues normalized.
"""
from pathlib import Path
from collections.abc import Mapping
import ctypes as C
import hashlib
import os
import subprocess

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(__file__).with_suffix('.cpp')
DIGEST = hashlib.sha256(SOURCE.read_bytes()).hexdigest()[:16]
LIBRARY = ROOT/'build'/'native'/f'source_quotient_{DIGEST}.so'


class Term(C.Structure):
    _fields_ = [('lo', C.c_uint64), ('hi', C.c_uint64), ('coefficient', C.c_int64)]


class NativePolynomial(Mapping):
    """Immutable, sorted 24-byte terms; the buffer is owned by this object."""
    def __init__(self, pointer, size, prime):
        self.buffer = (Term*size)()
        C.memmove(self.buffer, pointer, size*C.sizeof(Term))
        self.prime = prime

    def __len__(self):
        return len(self.buffer)

    def __iter__(self):
        for t in self.buffer:
            yield int(t.lo)+(int(t.hi) << 64)

    def items(self):
        for t in self.buffer:
            yield int(t.lo)+(int(t.hi) << 64), int(t.coefficient)

    def __getitem__(self, key):
        low, high = 0, len(self.buffer)
        while low < high:
            mid = (low+high)//2; t = self.buffer[mid]
            m = int(t.lo)+(int(t.hi) << 64)
            if m < key:
                low = mid+1
            elif m > key:
                high = mid
            else:
                return int(t.coefficient)
        raise KeyError(key)

    def __eq__(self, other):
        if not isinstance(other, Mapping) or len(self) != len(other):
            return False
        if isinstance(other, NativePolynomial):
            return self.prime == other.prime and bytes(self.buffer) == bytes(other.buffer)
        return all(other.get(m) == c for m, c in self.items())


def library():
    if not LIBRARY.exists():
        LIBRARY.parent.mkdir(parents=True, exist_ok=True)
        temporary = LIBRARY.with_suffix(f'.{os.getpid()}.so')
        subprocess.run([os.environ.get('CXX', 'g++'), '-std=c++17', '-O3',
                        '-shared', '-fPIC', str(SOURCE), '-o', str(temporary)], check=True)
        temporary.replace(LIBRARY)
    lib = C.CDLL(str(LIBRARY))
    term_pointer = C.POINTER(Term)
    signatures = {
        'e14_quotient_new': ([C.c_int64], C.c_void_p),
        'e14_quotient_delete': ([C.c_void_p], None),
        'e14_quotient_rule': ([C.c_void_p, C.c_uint64, C.c_uint64, term_pointer, C.c_size_t], None),
        'e14_quotient_normal': ([C.c_void_p, term_pointer, C.c_size_t], None),
        'e14_quotient_mul': ([C.c_void_p, term_pointer, C.c_size_t, term_pointer, C.c_size_t], None),
        'e14_quotient_output_size': ([C.c_void_p], C.c_size_t),
        'e14_quotient_output': ([C.c_void_p], term_pointer),
        'e14_rank_new': ([C.c_int64], C.c_void_p),
        'e14_rank_delete': ([C.c_void_p], None),
        'e14_rank_insert': ([C.c_void_p, term_pointer, C.c_size_t, term_pointer], C.c_int),
        'e14_rank_size': ([C.c_void_p], C.c_size_t),
        'e14_coordinates_new': ([C.c_int64], C.c_void_p),
        'e14_coordinates_delete': ([C.c_void_p], None),
        'e14_coordinates_size': ([C.c_void_p], C.c_size_t),
        'e14_coordinates_insert': ([C.c_void_p, term_pointer, C.c_size_t, term_pointer, C.c_size_t, term_pointer], C.c_int),
        'e14_coordinates_reduce': ([C.c_void_p, term_pointer, C.c_size_t], C.c_int),
        'e14_coordinates_output_size': ([C.c_void_p], C.c_size_t),
        'e14_coordinates_output': ([C.c_void_p], term_pointer),
    }
    for name, (args, result) in signatures.items():
        function = getattr(lib, name); function.argtypes = args; function.restype = result
    return lib


_LIBRARY = None


def get_library():
    global _LIBRARY
    if _LIBRARY is None:
        _LIBRARY = library()
    return _LIBRARY


def terms(poly, prime):
    if isinstance(poly, NativePolynomial):
        assert poly.prime == prime
        return poly.buffer
    assert all(isinstance(m, int) and 0 <= m < (1 << 105) for m in poly)
    result = (Term*len(poly))()
    for i, (m, coefficient) in enumerate(poly.items()):
        result[i] = Term(m & ((1 << 64)-1), m >> 64, coefficient % prime)
    return result


class NativeQuotient:
    def __init__(self, gb, prime, compact=False):
        assert 2 <= prime < (1 << 31)
        self.gb, self.p, self.lib = gb, prime, get_library()
        self.compact = compact
        self.ptr = self.lib.e14_quotient_new(prime)
        for lead, tail in gb:
            data = terms(tail, prime)
            self.lib.e14_quotient_rule(self.ptr, lead & ((1 << 64)-1), lead >> 64, data, len(data))

    def __del__(self):
        if getattr(self, 'ptr', None):
            self.lib.e14_quotient_delete(self.ptr); self.ptr = None

    def _output(self):
        n = self.lib.e14_quotient_output_size(self.ptr)
        data = self.lib.e14_quotient_output(self.ptr)
        if self.compact:
            return NativePolynomial(data, n, self.p)
        return {int(data[i].lo)+(int(data[i].hi) << 64): int(data[i].coefficient) for i in range(n)}

    def normal(self, poly):
        data = terms(poly, self.p)
        self.lib.e14_quotient_normal(self.ptr, data, len(data))
        return self._output()

    def mul(self, left, right):
        a, b = terms(left, self.p), terms(right, self.p)
        self.lib.e14_quotient_mul(self.ptr, a, len(a), b, len(b))
        return self._output()


class NativeRank:
    def __init__(self, prime):
        assert 2 <= prime < (1 << 31)
        self.p, self.lib = prime, get_library()
        self.ptr = self.lib.e14_rank_new(prime)

    def __del__(self):
        if getattr(self, 'ptr', None):
            self.lib.e14_rank_delete(self.ptr); self.ptr = None

    @property
    def rows(self):
        # Callers use len(rank.rows); exposing row coefficients is unnecessary.
        return range(self.lib.e14_rank_size(self.ptr))

    def insert(self, poly):
        data = terms(poly, self.p); pivot = Term()
        found = self.lib.e14_rank_insert(self.ptr, data, len(data), C.byref(pivot))
        return int(pivot.lo)+(int(pivot.hi) << 64) if found else None


class NativeCoordinateEchelon:
    """Exact counterpart of compute_eleven_quotient.CoordinateEchelon."""
    def __init__(self, prime):
        assert 2 <= prime < (1 << 31)
        self.prime, self.lib = prime, get_library()
        self.ptr = self.lib.e14_coordinates_new(prime)

    def __del__(self):
        if getattr(self, 'ptr', None):
            self.lib.e14_coordinates_delete(self.ptr); self.ptr = None

    @property
    def rows(self):
        return range(self.lib.e14_coordinates_size(self.ptr))

    def insert(self, polynomial, coordinates):
        assert all(isinstance(i, int) and 0 <= i < (1 << 64) for i in coordinates)
        data, image = terms(polynomial, self.prime), terms(coordinates, self.prime)
        pivot = Term()
        found = self.lib.e14_coordinates_insert(self.ptr, data, len(data), image, len(image), C.byref(pivot))
        assert found >= 0, 'Conflicting quotient coordinates'
        return int(pivot.lo)+(int(pivot.hi) << 64) if found else None

    def coordinates(self, polynomial):
        data = terms(polynomial, self.prime)
        status = self.lib.e14_coordinates_reduce(self.ptr, data, len(data))
        assert status == 0, 'Source vector outside certified span'
        n = self.lib.e14_coordinates_output_size(self.ptr)
        result = self.lib.e14_coordinates_output(self.ptr)
        return {int(result[i].lo): int(result[i].coefficient) for i in range(n)}
