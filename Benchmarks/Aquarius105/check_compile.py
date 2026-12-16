"""Compile CUDA kernels for Ada SM 8.9 in Linux CI. Does not launch them."""
import ctypes as C
from importlib.metadata import distribution
from pathlib import Path
import run

def main():
    pkg=distribution("nvidia-cuda-nvrtc-cu12")
    path=next(pkg.locate_file(p) for p in pkg.files if p.name=="libnvrtc.so.12")
    nv=C.CDLL(str(path))
    prog=C.c_void_p()
    src=Path(__file__).with_name("routes.cu").read_bytes()
    def check(rc):
        if rc:
            raise RuntimeError(f"NVRTC returned {rc}")
    check(nv.nvrtcCreateProgram(C.byref(prog),src,b"routes.cu",0,None,None))
    opts=(C.c_char_p*2)(b"--std=c++17",b"--gpu-architecture=compute_89")
    rc=nv.nvrtcCompileProgram(prog,2,opts)
    size=C.c_size_t()
    check(nv.nvrtcGetProgramLogSize(prog,C.byref(size)))
    log=C.create_string_buffer(size.value)
    check(nv.nvrtcGetProgramLog(prog,log))
    print(log.value.decode())
    check(rc)
    check(nv.nvrtcGetPTXSize(prog,C.byref(size)))
    buf=C.create_string_buffer(size.value)
    check(nv.nvrtcGetPTX(prog,buf))
    check(nv.nvrtcDestroyProgram(C.byref(prog)))
    names={op for spec in run.ROUTES.values() for op in spec[1:]} | {"roundtrip"}
    for name in names:
        if (".entry "+name+"(").encode() not in buf.value:
            raise RuntimeError(name)
    print("PASS NVRTC",pkg.version,len(names),"CUDA entry points, compute_89 PTX bytes",size.value)

if __name__=="__main__":
    main()
