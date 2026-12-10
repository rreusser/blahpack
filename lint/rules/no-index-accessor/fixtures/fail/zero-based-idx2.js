// target: lib/lapack/dsbgst/lib/base.js
// expect: accessor
// A 0-based index helper whose strides are parameters with short names (dsbgst's `idx2`).
function idx2( o, s1, s2, i, j ) {
	return o + ( i * s1 ) + ( j * s2 );
}

export default idx2;
