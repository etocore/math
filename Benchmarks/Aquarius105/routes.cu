// One byte per word. No external includes, shared between NVRTC and the CPU audit.
typedef unsigned char Byte;
typedef unsigned int U;
#define LANE U i = blockIdx.x * blockDim.x + threadIdx.x; if (i >= n) return
#define ARGS const Byte *a, const Byte *b, Byte *tmp, Byte *out, const Byte *table, U n
#define FN extern "C" __global__ void
#define AT(k) tmp[(unsigned long long)(k)*n + i]

__device__ inline U tick(U w) { return w >= 102 ? w-102 : w+3; }

// Code bits are unequal residues mod 3,5,7. They select ranks 105 * product.
__device__ inline U direct(U x, U y) {
    return (x%3 != y%3) | ((x%5 != y%5)<<1) | ((x%7 != y%7)<<2);
}

// Lift each modular difference into a scratch digit, XOR its nonzero test
// into a target bit and uncompute. A compiler may fold these operations.
template<U P> __device__ inline U compare(U x, U y, U target, U &z) {
    z = (z + x + P - (y%P)) % P;
    target ^= (z != 0);
    z = (z + y + P - (x%P)) % P;
    return target;
}
__device__ inline U joint(U x, U y, U bits=0) {
    U z=0;
    U r3=compare<3>(x,y,bits&1,z);
    U r5=compare<5>(x,y,(bits>>1)&1,z);
    U r7=compare<7>(x,y,(bits>>2)&1,z);
    return z ? 255 : r3 | (r5<<1) | (r7<<2);
}

// Digital version of cycle.py, paired. Layout is 70 trits then 10 words.
FN publish_trace(ARGS) {
    LANE;
    U x=a[i], y=b[i];
    #pragma unroll 5
    for (U q=0;q<5;q++) {
        AT(70+2*q)=x; AT(71+2*q)=y;
        #pragma unroll
        for (U j=0;j<7;j++) {
            AT(14*q+2*j)=x%3; AT(14*q+2*j+1)=y%3;
            x=tick(x); y=tick(y);
        }
    }
}
FN read_trace(ARGS) {
    LANE;
    U x=AT(70), y=AT(71), bad=0;
    #pragma unroll 5
    for (U q=0;q<5;q++) {
        bad |= x ^ AT(70+2*q); bad |= y ^ AT(71+2*q);
        #pragma unroll
        for (U j=0;j<7;j++) {
            bad |= (x%3) ^ AT(14*q+2*j);
            bad |= (y%3) ^ AT(14*q+2*j+1);
            x=tick(x); y=tick(y);
        }
    }
    out[i]=bad ? 255 : direct(x,y);
}
FN publish_checkpoint(ARGS) { LANE; AT(0)=a[i]; AT(1)=b[i]; }
FN read_checkpoint(ARGS) { LANE; out[i]=direct(AT(0),AT(1)); }
FN publish_joint(ARGS) { LANE; AT(0)=joint(a[i],b[i]); }
FN publish_direct(ARGS) { LANE; AT(0)=direct(a[i],b[i]); }
FN read_code(ARGS) { LANE; out[i]=AT(0); }
FN fused_joint(ARGS) { LANE; out[i]=joint(a[i],b[i]); }
FN flat(ARGS) { LANE; out[i]=direct(a[i],b[i]); }
FN lookup(ARGS) { LANE; U x=a[i], y=b[i]; out[i]=table[x>y ? x-y : y-x]; }

// Verification only. Exercise scratch restoration for arbitrary scratch values
// and arbitrary target bits against an independent expected value.
FN roundtrip(ARGS) {
    LANE;
    U x=a[i],y=b[i],bad=0;
    for (U k=0;k<8;k++) {
        U v=joint(x,y,k);
        bad |= v ^ (k ^ direct(x,y));
        bad |= joint(x,y,v) ^ k;
    }
    for (U k=0;k<7;k++) {
        U z=k;
        compare<7>(x,y,1,z); bad |= z^k;
        if (k<5) { compare<5>(x,y,1,z); bad |= z^k; }
        if (k<3) { compare<3>(x,y,1,z); bad |= z^k; }
    }
    out[i]=bad ? 255 : direct(x,y);
}
