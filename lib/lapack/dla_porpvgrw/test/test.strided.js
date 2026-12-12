/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dpotrf from './../../dpotrf/lib/base.js';
import dla_porpvgrw from './../lib/strided.js';
import fxUpper3x3 from './fixtures/upper_3x3.json' with { type: 'json' };
import fxLower3x3 from './fixtures/lower_3x3.json' with { type: 'json' };
import fxNcols0 from './fixtures/ncols_0.json' with { type: 'json' };
import fxNcols1Upper from './fixtures/ncols_1_upper.json' with { type: 'json' };
import fxNcols1Lower from './fixtures/ncols_1_lower.json' with { type: 'json' };
import fxUpper4x4 from './fixtures/upper_4x4.json' with { type: 'json' };
import fxLower4x4 from './fixtures/lower_4x4.json' with { type: 'json' };
import fxUpperZeroCol from './fixtures/upper_zero_col.json' with { type: 'json' };
import fxUpperRpvgrwLt1 from './fixtures/upper_rpvgrw_lt1.json' with { type: 'json' };
import fxLowerRpvgrwLt1 from './fixtures/lower_rpvgrw_lt1.json' with { type: 'json' };
import fxLowerZeroCol from './fixtures/lower_zero_col.json' with { type: 'json' };


// FUNCTIONS //

function approxEqual( actual, expected, tol, msg ) {
	const abs = Math.abs( actual - expected );
	const ref = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( abs <= tol * ref, msg + ' got=' + actual + ' expected=' + expected );
}


// TESTS //

test( 'dla_porpvgrw: main export is a function', function t() {
	assert.strictEqual( typeof dla_porpvgrw, 'function', 'is a function' );
});

test( 'dla_porpvgrw: throws TypeError for invalid uplo', function t() {
	assert.throws( function f() {
		dla_porpvgrw( 'invalid', 1, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 1 ), 1, 1, 0, new Float64Array( 2 ), 1, 0 );
	}, TypeError );
});

test( 'dla_porpvgrw: ncols=0 returns 1 (upper)', function t() {
	const r = dla_porpvgrw( 'upper', 0, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'dla_porpvgrw: ncols=0 returns 1 (lower)', function t() {
	const r = dla_porpvgrw( 'lower', 0, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'dla_porpvgrw: upper 1x1 trivial', function t() {
	// Rpvgrw is min( amax/umax, 1 ) so for amax > umax it is capped at 1.
	const WORK = new Float64Array( 2 );
	const AF = new Float64Array( [ 2.0 ] );
	const A = new Float64Array( [ 4.0 ] );
	const r = dla_porpvgrw( 'upper', 1, A, 1, 1, 0, AF, 1, 1, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
	approxEqual( WORK[ 0 ], 2.0, 1e-12, 'WORK[0] AF column max' );
	approxEqual( WORK[ 1 ], 4.0, 1e-12, 'WORK[1] A column max' );
});

test( 'dla_porpvgrw: lower 1x1 trivial', function t() {
	const WORK = new Float64Array( 2 );
	const AF = new Float64Array( [ 2.0 ] );
	const A = new Float64Array( [ 4.0 ] );
	const r = dla_porpvgrw( 'lower', 1, A, 1, 1, 0, AF, 1, 1, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
});

test( 'dla_porpvgrw: upper 2x2 trivial (rpvgrw=1)', function t() {
	// Column-major 2x2: A and AF identical, simple values.
	const WORK = new Float64Array( 4 );
	const AF = new Float64Array( [ 1.0, 0.0, 0.5, 1.0 ] );
	const A = new Float64Array( [ 1.0, 0.0, 0.5, 1.0 ] );
	const r = dla_porpvgrw( 'upper', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
	approxEqual( WORK[ 0 ], 1.0, 1e-12, 'WORK[0]' );
	approxEqual( WORK[ 1 ], 1.0, 1e-12, 'WORK[1]' );
	approxEqual( WORK[ 2 ], 1.0, 1e-12, 'WORK[2]' );
	approxEqual( WORK[ 3 ], 1.0, 1e-12, 'WORK[3]' );
});

test( 'dla_porpvgrw: lower 2x2 trivial (rpvgrw=1)', function t() {
	const WORK = new Float64Array( 4 );
	const AF = new Float64Array( [ 1.0, 0.5, 0.0, 1.0 ] );
	const A = new Float64Array( [ 1.0, 0.5, 0.0, 1.0 ] );
	const r = dla_porpvgrw( 'lower', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
});

test( 'dla_porpvgrw: upper rpvgrw < 1 (factor grows)', function t() {
	// A column 0 max = 1, AF column 0 max = 2 → ratio 0.5
	const WORK = new Float64Array( 4 );
	const AF = new Float64Array( [ 2.0, 0.0, 0.0, 1.0 ] );
	const A = new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	const r = dla_porpvgrw( 'upper', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 0.5, 1e-12, 'r' );
});

test( 'dla_porpvgrw: lower rpvgrw < 1 (factor grows)', function t() {
	const WORK = new Float64Array( 4 );
	const AF = new Float64Array( [ 2.0, 0.0, 0.0, 1.0 ] );
	const A = new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	const r = dla_porpvgrw( 'lower', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 0.5, 1e-12, 'r' );
});

test( 'dla_porpvgrw: upper umax=0 column is skipped', function t() {
	// Column 0 has all zero in AF → skipped (umax=0, no division).
	const WORK = new Float64Array( 4 );
	const AF = new Float64Array( [ 0.0, 0.0, 0.0, 2.0 ] );
	const A = new Float64Array( [ 0.0, 0.0, 0.0, 1.0 ] );
	const r = dla_porpvgrw( 'upper', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );

	// Column 0 skipped. Column 1: amax=1, umax=2 → 0.5.
	approxEqual( r, 0.5, 1e-12, 'r' );
});

test( 'dla_porpvgrw: lower umax=0 column is skipped', function t() {
	const WORK = new Float64Array( 4 );
	const AF = new Float64Array( [ 0.0, 0.0, 0.0, 2.0 ] );
	const A = new Float64Array( [ 0.0, 0.0, 0.0, 1.0 ] );
	const r = dla_porpvgrw( 'lower', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 0.5, 1e-12, 'r' );
});

test( 'dla_porpvgrw: upper 3x3 well-conditioned (identity)', function t() {
	// Identity A and AF: rpvgrw = 1.
	const WORK = new Float64Array( 6 );
	const AF = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] );
	const A = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] );
	const r = dla_porpvgrw( 'upper', 3, A, 1, 3, 0, AF, 1, 3, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
});

test( 'dla_porpvgrw: lower 3x3 well-conditioned (identity)', function t() {
	const WORK = new Float64Array( 6 );
	const AF = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] );
	const A = new Float64Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ] );
	const r = dla_porpvgrw( 'lower', 3, A, 1, 3, 0, AF, 1, 3, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
});

test( 'dla_porpvgrw: upper 3x3 ill-conditioned (rpvgrw small)', function t() {
	// AF column 1 has growth: max in A column 1 = 1, AF column 1 = 100.
	// Other columns: rpvgrw 1.
	const WORK = new Float64Array( 6 );
	const AF = new Float64Array([
		1.0,
		0.0,
		0.0,
		0.5,
		100.0,
		0.0,
		0.0,
		0.0,
		1.0
	]);
	const A = new Float64Array([
		1.0,
		0.0,
		0.0,
		0.5,
		1.0,
		0.0,
		0.0,
		0.0,
		1.0
	]);
	const r = dla_porpvgrw( 'upper', 3, A, 1, 3, 0, AF, 1, 3, 0, WORK, 1, 0 );

	// Column 1: amax=1, umax=100 → 0.01.
	approxEqual( r, 0.01, 1e-12, 'r' );
});

test( 'dla_porpvgrw: lower 3x3 ill-conditioned', function t() {
	const WORK = new Float64Array( 6 );
	const AF = new Float64Array([
		1.0,
		0.5,
		0.0,
		0.0,
		50.0,
		0.0,
		0.0,
		0.0,
		1.0
	]);
	const A = new Float64Array([
		1.0,
		0.5,
		0.0,
		0.0,
		1.0,
		0.0,
		0.0,
		0.0,
		1.0
	]);
	const r = dla_porpvgrw( 'lower', 3, A, 1, 3, 0, AF, 1, 3, 0, WORK, 1, 0 );

	// Column 1: amax=1, umax=50 → 0.02.
	approxEqual( r, 0.02, 1e-12, 'r' );
});

test( 'dla_porpvgrw: upper with stride and offset', function t() {
	// Verify offset shifts where reading begins.
	const WORK = new Float64Array( 4 );
	const AF = new Float64Array( [ 88.0, 88.0, 1.0, 0.5, 0.0, 1.0 ] );
	const A = new Float64Array( [ 99.0, 99.0, 1.0, 0.5, 0.0, 1.0 ] );
	const r = dla_porpvgrw( 'upper', 2, A, 1, 2, 2, AF, 1, 2, 2, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
});

test( 'dla_porpvgrw: rejects a non-unit WORK stride (workspace is contiguous scratch)', function t() {
	const WORK = new Float64Array( 8 );
	const AF = new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	const A = new Float64Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	assert.throws( function throws() {
		dla_porpvgrw( 'upper', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 2, 0 );
	}, RangeError );
});

test( 'dla_porpvgrw: upper 4x4 sample', function t() {
	// 4x4 SPD matrix with Cholesky factor.
	// A = [[10, 1, 1, 1], [1, 10, 1, 1], [1, 1, 10, 1], [1, 1, 1, 10]]
	// Use upper triangle (column-major): col0[0], col1[0..1], col2[0..2], col3[0..3]
	const WORK = new Float64Array( 8 );
	const AF = new Float64Array([
		10.0,
		0.0,
		0.0,
		0.0,
		1.0,
		10.0,
		0.0,
		0.0,
		1.0,
		1.0,
		10.0,
		0.0,
		1.0,
		1.0,
		1.0,
		10.0
	]);
	const A = new Float64Array([
		10.0,
		0.0,
		0.0,
		0.0,
		1.0,
		10.0,
		0.0,
		0.0,
		1.0,
		1.0,
		10.0,
		0.0,
		1.0,
		1.0,
		1.0,
		10.0
	]);
	const r = dla_porpvgrw( 'upper', 4, A, 1, 4, 0, AF, 1, 4, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
});

test( 'dla_porpvgrw: lower 4x4 sample', function t() {
	const WORK = new Float64Array( 8 );
	const AF = new Float64Array([
		10.0,
		1.0,
		1.0,
		1.0,
		0.0,
		10.0,
		1.0,
		1.0,
		0.0,
		0.0,
		10.0,
		1.0,
		0.0,
		0.0,
		0.0,
		10.0
	]);
	const A = new Float64Array([
		10.0,
		1.0,
		1.0,
		1.0,
		0.0,
		10.0,
		1.0,
		1.0,
		0.0,
		0.0,
		10.0,
		1.0,
		0.0,
		0.0,
		0.0,
		10.0
	]);
	const r = dla_porpvgrw( 'lower', 4, A, 1, 4, 0, AF, 1, 4, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
});

test( 'dla_porpvgrw: takes minimum across columns', function t() {
	// Different ratios per column: rpvgrw is the minimum.
	// Col 0: amax=1, umax=2 → 0.5.
	// Col 1: amax=2, umax=8 → 0.25.
	const WORK = new Float64Array( 4 );
	const AF = new Float64Array([
		2.0,
		0.0,
		2.0,
		8.0
	]);
	const A = new Float64Array([
		1.0,
		0.0,
		2.0,
		2.0
	]);
	const r = dla_porpvgrw( 'upper', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 0.25, 1e-12, 'r' );
});

test( 'dla_porpvgrw: negative entries use absolute value', function t() {
	const WORK = new Float64Array( 4 );
	const AF = new Float64Array( [ -3.0, 0.0, 0.0, -4.0 ] );
	const A = new Float64Array( [ -3.0, 0.0, 0.0, -4.0 ] );
	const r = dla_porpvgrw( 'upper', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
	approxEqual( WORK[ 0 ], 3.0, 1e-12, 'WORK[0]' );
	approxEqual( WORK[ 1 ], 4.0, 1e-12, 'WORK[1]' );
});


// FIXTURE CASES //

var NMAX = 4;

/**
* Builds an `NMAX`-by-`NMAX` column-major matrix from 1-based `[ row, col, value ]` entries.
*
* @private
* @param {Array} entries - matrix entries
* @returns {Float64Array} matrix
*/
function buildMatrix( entries ) {
	var M;
	var e;
	var k;
	M = new Float64Array( NMAX * NMAX );
	for ( k = 0; k < entries.length; k++ ) {
		e = entries[ k ];
		M[ ( e[ 0 ] - 1 ) + ( ( e[ 1 ] - 1 ) * NMAX ) ] = e[ 2 ];
	}
	return M;
}

// Inputs replicate `test/fortran/test_dla_porpvgrw.f90`; `af: 'potrf'` means AF = chol(A) via dpotrf.
var UPPER3 = [ [ 1, 1, 4 ], [ 1, 2, 2 ], [ 1, 3, -2 ], [ 2, 2, 5 ], [ 2, 3, 1 ], [ 3, 3, 14 ] ];
var LOWER3 = [ [ 1, 1, 4 ], [ 2, 1, 2 ], [ 3, 1, -2 ], [ 2, 2, 5 ], [ 3, 2, 1 ], [ 3, 3, 14 ] ];
var CASES = [
	{ fx: fxUpper3x3, uplo: 'upper', ncols: 3, a: UPPER3, af: 'potrf' },
	{ fx: fxLower3x3, uplo: 'lower', ncols: 3, a: LOWER3, af: 'potrf' },

	// ncols=0: the Fortran program passes the arrays left over from case 2.
	{ fx: fxNcols0, uplo: 'upper', ncols: 0, a: LOWER3, af: 'potrf-lower' },
	{ fx: fxNcols1Upper, uplo: 'upper', ncols: 1, a: [ [ 1, 1, 9 ] ], af: [ [ 1, 1, 3 ] ] },
	{ fx: fxNcols1Lower, uplo: 'lower', ncols: 1, a: [ [ 1, 1, 9 ] ], af: [ [ 1, 1, 3 ] ] },
	{ fx: fxUpper4x4, uplo: 'upper', ncols: 4, a: [ [ 1, 1, 10 ], [ 1, 2, 1 ], [ 1, 3, 2 ], [ 1, 4, 0.5 ], [ 2, 2, 10 ], [ 2, 3, 1 ], [ 2, 4, 1.5 ], [ 3, 3, 10 ], [ 3, 4, 2 ], [ 4, 4, 10 ] ], af: 'potrf' },
	{ fx: fxLower4x4, uplo: 'lower', ncols: 4, a: [ [ 1, 1, 10 ], [ 2, 1, 1 ], [ 3, 1, 2 ], [ 4, 1, 0.5 ], [ 2, 2, 10 ], [ 3, 2, 1 ], [ 4, 2, 1.5 ], [ 3, 3, 10 ], [ 4, 3, 2 ], [ 4, 4, 10 ] ], af: 'potrf' },
	{ fx: fxUpperZeroCol, uplo: 'upper', ncols: 3, a: [ [ 1, 1, 4 ], [ 1, 2, 2 ], [ 1, 3, 1 ], [ 2, 2, 5 ], [ 2, 3, 3 ], [ 3, 3, 7 ] ], af: [ [ 1, 1, 2 ], [ 1, 2, 1 ], [ 1, 3, 0.5 ], [ 3, 3, 2.5 ] ] },
	{ fx: fxUpperRpvgrwLt1, uplo: 'upper', ncols: 3, a: [ [ 1, 1, 2 ], [ 1, 2, 1 ], [ 1, 3, 0.5 ], [ 2, 2, 3 ], [ 2, 3, 1 ], [ 3, 3, 4 ] ], af: [ [ 1, 1, 4 ], [ 1, 2, 2 ], [ 1, 3, 1 ], [ 2, 2, 6 ], [ 2, 3, 3 ], [ 3, 3, 8 ] ] },
	{ fx: fxLowerRpvgrwLt1, uplo: 'lower', ncols: 3, a: [ [ 1, 1, 2 ], [ 2, 1, 1 ], [ 3, 1, 0.5 ], [ 2, 2, 3 ], [ 3, 2, 1 ], [ 3, 3, 4 ] ], af: [ [ 1, 1, 4 ], [ 2, 1, 2 ], [ 3, 1, 1 ], [ 2, 2, 6 ], [ 3, 2, 3 ], [ 3, 3, 8 ] ] },
	{ fx: fxLowerZeroCol, uplo: 'lower', ncols: 3, a: [ [ 1, 1, 4 ], [ 2, 1, 2 ], [ 3, 1, 1 ], [ 2, 2, 5 ], [ 3, 2, 3 ], [ 3, 3, 7 ] ], af: [ [ 1, 1, 2 ], [ 2, 1, 1 ], [ 3, 1, 0.5 ], [ 3, 3, 2.5 ] ] }
];

CASES.forEach( function each( tc ) {
	test( 'dla_porpvgrw: matches fixture ' + tc.fx.name, function t() {
		var WORK;
		var info;
		var AF;
		var A;
		var r;
		var i;
		A = buildMatrix( tc.a );
		if ( typeof tc.af === 'string' ) {
			AF = buildMatrix( tc.a );
			info = dpotrf( ( tc.af === 'potrf-lower' ) ? 'lower' : tc.uplo, ( tc.af === 'potrf-lower' ) ? 3 : tc.ncols, AF, 1, NMAX, 0 );
			assert.strictEqual( info, 0, 'dpotrf info' );
		} else {
			AF = buildMatrix( tc.af );
		}
		WORK = new Float64Array( 2 * NMAX );
		r = dla_porpvgrw( tc.uplo, tc.ncols, A, 1, NMAX, 0, AF, 1, NMAX, 0, WORK, 1, 0 );
		approxEqual( r, tc.fx.result, 1e-14, 'result' );
		if ( tc.fx.work ) {
			for ( i = 0; i < tc.fx.work.length; i++ ) {
				approxEqual( WORK[ i ], tc.fx.work[ i ], 1e-14, 'WORK[' + i + ']' );
			}
		}
	});
});
