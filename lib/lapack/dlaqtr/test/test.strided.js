/* eslint-disable no-restricted-syntax, max-len, max-statements, max-lines-per-function, vars-on-top */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlaqtr from './../lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };


// FUNCTIONS //

/**
* Asserts a single relative-tolerance comparison.
*
* @private
* @param {number} got - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( got, expected, tol, msg ) {
	const bound = tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	if ( !( Math.abs( got - expected ) <= bound ) ) {
		throw new Error( msg + ': expected ' + expected + ', got ' + got );
	}
}

/**
* Loads a column-major matrix into a Float64Array using `LDT=4`.
*
* @private
* @param {Array} entries - list of [i, j, value] tuples (1-based)
* @returns {Float64Array} matrix
*/
function buildT( entries ) {
	const T = new Float64Array( 16 );
	let i;
	for ( i = 0; i < entries.length; i++ ) {
		T[ ( entries[ i ][ 0 ] - 1 ) + ( ( entries[ i ][ 1 ] - 1 ) * 4 ) ] = entries[ i ][ 2 ];
	}
	return T;
}


// CONSTANTS //

const TOL = 1e-12;
const BIG_SENTINEL = 4.9896007738368e+291; // 2^969, half of BIGNUM


// TESTS //

test( 'dlaqtr is a function', function t() {
	assert.strictEqual( typeof dlaqtr, 'function', 'is a function' );
});

test( 'dlaqtr: n0_quick', function t() {
	const scale = new Float64Array( 1 );
	const T = new Float64Array( 16 );
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	const out = dlaqtr( false, true, 0, T, 1, 4, 0, b, 1, 0, 0, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: real_notran_n1', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT( [ [ 1, 1, 2.0 ] ] );
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	x[ 0 ] = 6.0;
	const out = dlaqtr( false, true, 1, T, 1, 4, 0, b, 1, 0, 0, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], 3.0, TOL, 'X1' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: real_notran_n3_triangular', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT([
		[ 1, 1, 2.0 ], [ 1, 2, 1.0 ], [ 1, 3, 3.0 ],
		[ 2, 2, 3.0 ], [ 2, 3, -1.0 ],
		[ 3, 3, 4.0 ]
	]);
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	x[ 0 ] = 10.0; x[ 1 ] = 5.0; x[ 2 ] = 8.0;
	const out = dlaqtr( false, true, 3, T, 1, 4, 0, b, 1, 0, 0, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], 8.33333333333333259e-1, TOL, 'X1' );
	assertClose( x[ 1 ], 2.33333333333333348, TOL, 'X2' );
	assertClose( x[ 2 ], 2.0, TOL, 'X3' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: real_trans_n3_triangular', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT([
		[ 1, 1, 2.0 ], [ 1, 2, 1.0 ], [ 1, 3, 3.0 ],
		[ 2, 2, 3.0 ], [ 2, 3, -1.0 ],
		[ 3, 3, 4.0 ]
	]);
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	x[ 0 ] = 10.0; x[ 1 ] = 5.0; x[ 2 ] = 8.0;
	const out = dlaqtr( true, true, 3, T, 1, 4, 0, b, 1, 0, 0, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], 5.0, TOL, 'X1' );
	assertClose( x[ 1 ], 0.0, TOL, 'X2' );
	assertClose( x[ 2 ], -1.75, TOL, 'X3' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: real_notran_n3_2x2block', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT([
		[ 1, 1, 5.0 ], [ 1, 2, 2.0 ], [ 1, 3, 1.0 ],
		[ 2, 2, 1.0 ], [ 2, 3, 3.0 ],
		[ 3, 2, -4.0 ], [ 3, 3, 1.0 ]
	]);
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	x[ 0 ] = 1.0; x[ 1 ] = 2.0; x[ 2 ] = 3.0;
	const out = dlaqtr( false, true, 3, T, 1, 4, 0, b, 1, 0, 0, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], 2.46153846153846084e-1, TOL, 'X1' );
	assertClose( x[ 1 ], -5.38461538461538436e-1, TOL, 'X2' );
	assertClose( x[ 2 ], 8.46153846153846145e-1, TOL, 'X3' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: real_trans_n3_2x2block', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT([
		[ 1, 1, 5.0 ], [ 1, 2, 2.0 ], [ 1, 3, 1.0 ],
		[ 2, 2, 1.0 ], [ 2, 3, 3.0 ],
		[ 3, 2, -4.0 ], [ 3, 3, 1.0 ]
	]);
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	x[ 0 ] = 1.0; x[ 1 ] = 2.0; x[ 2 ] = 3.0;
	const out = dlaqtr( true, true, 3, T, 1, 4, 0, b, 1, 0, 0, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], 2.0e-1, TOL, 'X1' );
	assertClose( x[ 1 ], 9.84615384615384559e-1, TOL, 'X2' );
	assertClose( x[ 2 ], -1.53846153846153882e-1, TOL, 'X3' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: complex_notran_n2', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT( [ [ 1, 1, 3.0 ], [ 1, 2, 1.0 ], [ 2, 2, 2.0 ] ] );
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	b[ 0 ] = 0.5; b[ 1 ] = 0.25;
	x[ 0 ] = 4.0; x[ 1 ] = 3.0;
	x[ 2 ] = 1.0; x[ 3 ] = 2.0;
	const out = dlaqtr( false, false, 2, T, 1, 4, 0, b, 1, 0, 1.5, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], 8.62702702702702662e-1, TOL, 'X1' );
	assertClose( x[ 1 ], 1.43999999999999995, TOL, 'X2' );
	assertClose( x[ 2 ], 9.62162162162162327e-2, TOL, 'X3' );
	assertClose( x[ 3 ], -8.0e-2, TOL, 'X4' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: complex_trans_n2', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT( [ [ 1, 1, 3.0 ], [ 1, 2, 1.0 ], [ 2, 2, 2.0 ] ] );
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	b[ 0 ] = 0.5; b[ 1 ] = 0.25;
	x[ 0 ] = 4.0; x[ 1 ] = 3.0;
	x[ 2 ] = 1.0; x[ 3 ] = 2.0;
	const out = dlaqtr( true, false, 2, T, 1, 4, 0, b, 1, 0, 1.5, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], 1.24324324324324320, TOL, 'X1' );
	assertClose( x[ 1 ], 9.40540540540540371e-2, TOL, 'X2' );
	assertClose( x[ 2 ], 5.40540540540540460e-1, TOL, 'X3' );
	assertClose( x[ 3 ], 9.55675675675675795e-1, TOL, 'X4' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: complex_notran_n3_2x2', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT([
		[ 1, 1, 4.0 ], [ 1, 2, 1.0 ], [ 1, 3, 0.5 ],
		[ 2, 2, 1.0 ], [ 2, 3, 2.0 ],
		[ 3, 2, -3.0 ], [ 3, 3, 1.0 ]
	]);
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	b[ 0 ] = 0.3; b[ 1 ] = 0.2; b[ 2 ] = 0.1;
	x[ 0 ] = 1.0; x[ 1 ] = 2.0; x[ 2 ] = 3.0;
	x[ 3 ] = 0.5; x[ 4 ] = 0.25; x[ 5 ] = 0.125;
	const out = dlaqtr( false, false, 3, T, 1, 4, 0, b, 1, 0, 0.8, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], 2.32793634301344615e-1, TOL, 'X1' );
	assertClose( x[ 1 ], -5.61549049514526999e-1, TOL, 'X2' );
	assertClose( x[ 2 ], 1.43791153602916544, TOL, 'X3' );
	assertClose( x[ 3 ], -1.76902850070340817e-2, TOL, 'X4' );
	assertClose( x[ 4 ], 3.92842528179755179e-1, TOL, 'X5' );
	assertClose( x[ 5 ], 1.53198355715933210e-1, TOL, 'X6' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: complex_trans_n3_2x2', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT([
		[ 1, 1, 4.0 ], [ 1, 2, 1.0 ], [ 1, 3, 0.5 ],
		[ 2, 2, 1.0 ], [ 2, 3, 2.0 ],
		[ 3, 2, -3.0 ], [ 3, 3, 1.0 ]
	]);
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	b[ 0 ] = 0.3; b[ 1 ] = 0.2; b[ 2 ] = 0.1;
	x[ 0 ] = 1.0; x[ 1 ] = 2.0; x[ 2 ] = 3.0;
	x[ 3 ] = 0.5; x[ 4 ] = 0.25; x[ 5 ] = 0.125;
	const out = dlaqtr( true, false, 3, T, 1, 4, 0, b, 1, 0, 0.8, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], 2.39279055313859540e-1, TOL, 'X1' );
	assertClose( x[ 1 ], 1.58305507534774059, TOL, 'X2' );
	assertClose( x[ 2 ], 1.46456094072418899e-2, TOL, 'X3' );
	assertClose( x[ 3 ], 1.42945929148539458e-1, TOL, 'X4' );
	assertClose( x[ 4 ], 2.41266889663022011e-1, TOL, 'X5' );
	assertClose( x[ 5 ], -3.93362350843134256e-1, TOL, 'X6' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});

test( 'dlaqtr: real_notran_n4_zero_rhs', function t() {
	const scale = new Float64Array( 1 );
	const T = buildT([
		[ 1, 1, 2.0 ], [ 1, 2, 1.0 ], [ 1, 3, 0.5 ], [ 1, 4, 0.25 ],
		[ 2, 2, 3.0 ], [ 2, 3, 1.0 ], [ 2, 4, 0.5 ],
		[ 3, 3, 1.0 ], [ 3, 4, 2.0 ],
		[ 4, 3, -3.0 ], [ 4, 4, 1.0 ]
	]);
	const b = new Float64Array( 4 );
	const x = new Float64Array( 8 );
	const WORK = new Float64Array( 4 );
	x[ 2 ] = 1.0;
	const out = dlaqtr( false, true, 4, T, 1, 4, 0, b, 1, 0, 0, scale, x, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, 0 );
	assertClose( x[ 0 ], -2.97619047619047603e-2, TOL, 'X1' );
	assertClose( x[ 1 ], -1.19047619047619027e-1, TOL, 'X2' );
	assertClose( x[ 2 ], 1.42857142857142849e-1, TOL, 'X3' );
	assertClose( x[ 3 ], 4.28571428571428548e-1, TOL, 'X4' );
	assertClose( scale[ 0 ], 1.0, TOL, 'scale' );
});



// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every LTRAN x LREAL, real Schur forms T
// with a 2x2 block first (second for the complex system, whose first block is
// 1x1), in the middle, last, none, or as many as fit, over eleven input
// families (well conditioned; a tiny or zero block, so SMIN perturbs it and
// INFO is 1 or 2; a tiny block under a right-hand side near BIGNUM * SMIN; a
// right-hand side above BIGNUM; off-diagonals near BIGNUM in one column;
// log-uniform magnitudes over the whole range and over half of it; large
// off-diagonals; every entry near SMLNUM; one block, B and W near BIGNUM; one
// block near the SMIN threshold EPS * ||T||), plus cases found by mutating
// base.js, and the reference outputs x, SCALE and INFO
// (`test/fortran/test_dlaqtr.f90`), which the JS matches bit for bit (the same
// operations in the same order). Each case runs three times: column-major with
// the fixture's LDT (LDT > N for most), the rows past N, the B vector and W
// (LREAL = true: never read), and WORK poisoned with NaN, unit strides and a
// sentinel near BIGNUM past x (and over the imaginary half when LREAL = true),
// so a read past the end of x (an `idamax` count one long) changes the
// scaling; then a padded, strided, offset layout, and
// a row-major one, which must agree with the first bit for bit.

/**
* Returns the buffer indices of a strided vector.
*
* @private
* @param {NonNegativeInteger} N - length
* @param {integer} s - stride
* @param {NonNegativeInteger} o - offset
* @returns {Array} indices
*/
function indices( N, s, o ) {
	const out = [];
	let i;
	for ( i = 0; i < N; i++ ) {
		out.push( o + ( i * s ) );
	}
	return out;
}

/**
* Returns the entries of a strided vector, and asserts that every other slot still holds the sentinel.
*
* @private
* @param {Float64Array} v - buffer
* @param {Array} idx - indices of the vector's entries
* @param {number} fill - sentinel
* @param {string} msg - message
* @returns {Array} entries
*/
function gather( v, idx, fill, msg ) {
	const out = [];
	let i;
	for ( i = 0; i < idx.length; i++ ) {
		out.push( v[ idx[ i ] ] );
	}
	for ( i = 0; i < v.length; i++ ) {
		if ( idx.indexOf( i ) < 0 ) {
			assert.ok( Object.is( v[ i ], fill ), msg + ': slot ' + i + ' outside the vector was written (' + v[ i ] + ')' );
		}
	}
	return out;
}

/**
* Solves one battery case in a given layout.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`sT1`, `sT2`, `oT`, `sb`, `ob`, `sx`, `ox`, `ow`, `pad`)
* @returns {Object} results
*/
function solveBattery( tc, lay ) {
	const N = tc.N;
	const n1 = ( tc.lreal ) ? N : 2 * N;
	const T = new Float64Array( lay.oT + ( Math.max( lay.sT1, lay.sT2 ) * ( N + 1 ) ) + lay.pad );
	const b = new Float64Array( lay.ob + ( lay.sb * N ) + lay.pad );
	const x = new Float64Array( lay.ox + ( lay.sx * 2 * N ) + lay.pad );
	const WORK = new Float64Array( lay.ow + N + lay.pad );
	const scale = new Float64Array([ -1.0 ]);
	const xi = indices( n1, lay.sx, lay.ox );
	let info;
	let i;
	let j;
	T.fill( NaN );
	b.fill( NaN );
	x.fill( BIG_SENTINEL );
	WORK.fill( NaN );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			T[ lay.oT + ( i * lay.sT1 ) + ( j * lay.sT2 ) ] = tc.T[ i + ( j * tc.ldt ) ];
		}
		if ( !tc.lreal ) {
			b[ lay.ob + ( j * lay.sb ) ] = tc.b[ j ];
		}
	}
	for ( i = 0; i < n1; i++ ) {
		x[ xi[ i ] ] = tc.x0[ i ];
	}
	info = dlaqtr( tc.ltran === 1, tc.lreal === 1, N, T, lay.sT1, lay.sT2, lay.oT, b, lay.sb, lay.ob, ( tc.lreal ) ? NaN : tc.w[ 0 ], scale, x, lay.sx, lay.ox, WORK, 1, lay.ow ); // eslint-disable-line max-len
	return {
		'info': info,
		'scale': scale[ 0 ],
		'x': gather( x, xi, BIG_SENTINEL, tc.name + ': x' )
	};
}

test( 'dlaqtr.strided: reference battery (x, scale, info; poisoned storage; sentinels; layout invariance)', function t() {
	const layouts = [
		{
			'sT1': 2,
			'sT2': 0,
			'oT': 2,
			'sb': 2,
			'ob': 1,
			'sx': 2,
			'ox': 3,
			'ow': 3,
			'pad': 2
		},
		{
			'sT1': 0,
			'sT2': 1,
			'oT': 2,
			'sb': 3,
			'ob': 0,
			'sx': 3,
			'ox': 1,
			'ow': 1,
			'pad': 2
		}
	];
	const unit = {
		'sT1': 1,
		'sT2': 0,
		'oT': 0,
		'sb': 1,
		'ob': 0,
		'sx': 1,
		'ox': 0,
		'ow': 0,
		'pad': 3
	};
	let other;
	let base;
	let tc;
	let k;
	let m;
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		unit.sT2 = tc.ldt;
		layouts[ 0 ].sT2 = ( 2 * tc.N ) + 3;
		layouts[ 1 ].sT1 = tc.N + 2;
		base = solveBattery( tc, unit );
		assert.equal( base.info, tc.info, tc.name + ': info' );
		assert.ok( Object.is( base.scale, tc.scale ), tc.name + ': scale expected ' + tc.scale + ', got ' + base.scale );
		assert.deepStrictEqual( base.x, tc.x.map( Number ), tc.name + ': x' ); // the Fortran program writes a NaN as "NaN"
		for ( m = 0; m < layouts.length; m++ ) {
			other = solveBattery( tc, layouts[ m ] );
			assert.equal( other.info, base.info, tc.name + ': layout ' + m + ' info' );
			assert.ok( Object.is( other.scale, base.scale ), tc.name + ': layout ' + m + ' scale' );
			assert.deepStrictEqual( other.x, base.x, tc.name + ': layout ' + m + ' x' );
		}
	}
});
