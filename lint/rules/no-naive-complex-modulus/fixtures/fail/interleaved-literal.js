// target: lib/lapack/ztgex2/lib/base.js
// expect: naive
function abs22( Sv ) {
	return Math.sqrt( ( Sv[ 6 ] * Sv[ 6 ] ) + ( Sv[ 7 ] * Sv[ 7 ] ) );
}

export default abs22;
