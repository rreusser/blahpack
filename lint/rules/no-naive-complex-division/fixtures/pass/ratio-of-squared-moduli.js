// target: lib/lapack/zlargv/lib/base.js
// The reference's own SQRT( ONE + G2 / F2 ): a real ratio of squared moduli.
function ratio( fr, fi, gr, gi ) {
	const f2 = ( fr * fr ) + ( fi * fi );
	const g2 = ( gr * gr ) + ( gi * gi );
	return Math.sqrt( 1.0 + ( g2 / f2 ) );
}

export default ratio;
