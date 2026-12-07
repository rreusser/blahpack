// target: lib/lapack/zgetrf/lib/base.js
import Complex128 from '@stdlib/complex/float64/ctor';

const CNEGONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)

export default CNEGONE;
