// target: lib/lapack/dlansf/lib/base.js
// expect: accessor
// A one-dimensional accessor written as an arrow function (dlansf's `wi`).
function dlansf( N, WORK, strideWork, offsetWork ) {
	var s = 0.0;
	var k;
	const wi = ( k1 ) => offsetWork + ( ( k1 - 1 ) * strideWork );
	for ( k = 1; k <= N; k++ ) {
		s += WORK[ wi( k ) ];
	}
	return s;
}

export default dlansf;
