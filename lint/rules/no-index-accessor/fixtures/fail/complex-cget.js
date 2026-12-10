// target: lib/lapack/zlaqr5/lib/base.js
// expect: accessor
// A complex getter that names the index in a declaration (zlaqr5's `cget`).
function cget( v, s1, s2, o, i, j ) {
	const idx = o + ( ( i - 1 ) * s1 ) + ( ( j - 1 ) * s2 );
	return [ v[ idx ], v[ idx + 1 ] ];
}

export default cget;
