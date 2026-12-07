// target: lib/lapack/dla_geamv/lib/strided.js
// Only base.js carries the translation: a wrapper of a routine that calls SIGN
// (here one with a MERGED count) need not call copysign.
import base from './base.js';

function strided( trans, M, N, alpha, A, sa1, sa2, oa, x, sx, ox, beta, y, sy, oy ) {
	return base( trans, M, N, alpha, A, sa1, sa2, oa, x, sx, ox, beta, y, sy, oy );
}

export default strided;
