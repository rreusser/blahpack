// target: lib/lapack/dlaqr5/lib/base.js
// Direct indexing with a 1-based base inside the routine itself.
function dlaqr5( N, H, strideH1, strideH2, offsetH ) {
	const bH = offsetH - strideH1 - strideH2;
	let s = 0.0;
	let j;
	for ( j = 1; j <= N; j++ ) {
		s += H[ bH + ( j * strideH1 ) + ( j * strideH2 ) ];
	}
	return s;
}

export default dlaqr5;
