"""Minimal BIOM-2.1 (HDF5) reader using ctypes on the system libhdf5 (no h5py available).
Writes a dense ASV x sample TSV."""
import ctypes, sys, numpy as np, pandas as pd, glob

lib = ctypes.CDLL(glob.glob('/usr/lib/x86_64-linux-gnu/libhdf5_serial.so*')[0])
hid_t = ctypes.c_int64
herr_t = ctypes.c_int
hsize_t = ctypes.c_uint64
H5P_DEFAULT = 0
H5F_ACC_RDONLY = 0
H5S_ALL = 0
H5T_VARIABLE = ctypes.c_size_t(-1).value

lib.H5open()
def gvar(name):  # global hid_t variables like H5T_NATIVE_INT_g
    return hid_t.in_dll(lib, name).value

lib.H5Fopen.restype = hid_t; lib.H5Fopen.argtypes = [ctypes.c_char_p, ctypes.c_uint, hid_t]
lib.H5Dopen2.restype = hid_t; lib.H5Dopen2.argtypes = [hid_t, ctypes.c_char_p, hid_t]
lib.H5Dget_space.restype = hid_t; lib.H5Dget_space.argtypes = [hid_t]
lib.H5Sget_simple_extent_npoints.restype = ctypes.c_int64; lib.H5Sget_simple_extent_npoints.argtypes = [hid_t]
lib.H5Dread.restype = herr_t; lib.H5Dread.argtypes = [hid_t, hid_t, hid_t, hid_t, hid_t, ctypes.c_void_p]
lib.H5Tcopy.restype = hid_t; lib.H5Tcopy.argtypes = [hid_t]
lib.H5Tset_size.restype = herr_t; lib.H5Tset_size.argtypes = [hid_t, ctypes.c_size_t]
lib.H5Dclose.argtypes = [hid_t]; lib.H5Sclose.argtypes = [hid_t]; lib.H5Fclose.argtypes = [hid_t]

def read_numeric(f, path, ctype, npdtype, native_name):
    d = lib.H5Dopen2(f, path.encode(), H5P_DEFAULT); assert d >= 0, path
    s = lib.H5Dget_space(d); n = lib.H5Sget_simple_extent_npoints(s)
    buf = (ctype * n)()
    assert lib.H5Dread(d, gvar(native_name), H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0
    arr = np.frombuffer(buf, dtype=npdtype).copy()
    lib.H5Sclose(s); lib.H5Dclose(d); return arr

lib.H5Dget_type.restype = hid_t; lib.H5Dget_type.argtypes = [hid_t]
lib.H5Tget_size.restype = ctypes.c_size_t; lib.H5Tget_size.argtypes = [hid_t]
lib.H5Tis_variable_str.restype = ctypes.c_int; lib.H5Tis_variable_str.argtypes = [hid_t]
def read_vlen_str(f, path):
    d = lib.H5Dopen2(f, path.encode(), H5P_DEFAULT); assert d >= 0, path
    s = lib.H5Dget_space(d); n = lib.H5Sget_simple_extent_npoints(s)
    ft = lib.H5Dget_type(d)
    if lib.H5Tis_variable_str(ft) > 0:
        t = lib.H5Tcopy(ft)
        buf = (ctypes.c_char_p * n)()
        assert lib.H5Dread(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0
        out = [buf[i].decode() for i in range(n)]
    else:
        sz = lib.H5Tget_size(ft)
        buf = ctypes.create_string_buffer(sz * n)
        assert lib.H5Dread(d, ft, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0
        raw = buf.raw
        out = [raw[i*sz:(i+1)*sz].split(b'\x00')[0].decode() for i in range(n)]
    lib.H5Sclose(s); lib.H5Dclose(d); return out

def read_biom(path):
    f = lib.H5Fopen(path.encode(), H5F_ACC_RDONLY, H5P_DEFAULT); assert f >= 0
    obs = read_vlen_str(f, '/observation/ids'); smp = read_vlen_str(f, '/sample/ids')
    data = read_numeric(f, '/observation/matrix/data', ctypes.c_double, np.float64, 'H5T_NATIVE_DOUBLE_g')
    idx = read_numeric(f, '/observation/matrix/indices', ctypes.c_int32, np.int32, 'H5T_NATIVE_INT_g')
    ptr = read_numeric(f, '/observation/matrix/indptr', ctypes.c_int32, np.int32, 'H5T_NATIVE_INT_g')
    lib.H5Fclose(f)
    M = np.zeros((len(obs), len(smp)))
    for i in range(len(obs)):
        a, b = ptr[i], ptr[i+1]
        M[i, idx[a:b]] = data[a:b]
    return pd.DataFrame(M, index=obs, columns=smp)

if __name__ == '__main__':
    df = read_biom(sys.argv[1])
    df.index.name = 'ASV'
    df.to_csv(sys.argv[2], sep='\t')
    print(df.shape, 'total reads', df.values.sum(), 'min/max depth', df.sum().min(), df.sum().max())
