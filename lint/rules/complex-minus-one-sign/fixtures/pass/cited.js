// target: lib/lapack/ztgsyl/lib/base.js
import Complex128 from '@stdlib/complex/float64/ctor';

// The reference writes DCMPLX( -ONE, ZERO ), which is (-1, +0).
const CNEGONE = new Complex128( -1.0, 0.0 );

export default CNEGONE;
