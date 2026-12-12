/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zpotrf from './../../zpotrf/lib/base.js';
import zla_porpvgrw from './../lib/index.js';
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

// Build a Complex128Array from interleaved real/imag float pairs.
function cArr( pairs ) {
	const f = new Float64Array( pairs.length );
	let i;
	for ( i = 0; i < pairs.length; i++ ) {
		f[ i ] = pairs[ i ];
	}
	return new Complex128Array( f.buffer );
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zla_porpvgrw, 'function', 'is a function' );
});

test( 'main export has an strided method', function t() {
	assert.strictEqual( typeof zla_porpvgrw.strided, 'function', 'has strided method' );
});

test( 'strided throws TypeError for invalid uplo', function t() {
	assert.throws( function f() {
		zla_porpvgrw.strided( 'invalid', 1, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Float64Array( 2 ), 1, 0 );
	}, TypeError );
});

test( 'strided ncols=0 returns 1', function t() {
	const r = zla_porpvgrw.strided( 'upper', 0, new Complex128Array( 0 ), 1, 1, 0, new Complex128Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'strided ncols=0 returns 1 (lower)', function t() {
	const r = zla_porpvgrw.strided( 'lower', 0, new Complex128Array( 0 ), 1, 1, 0, new Complex128Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'strided upper 2x2 trivial (rpvgrw=1)', function t() {
	// A = [[1,0],[*,1]] (upper triangle stored in [0,0] and [0,1] and [1,1]).
	// AF = same.
	const A = cArr( [ 1, 0, 0, 0, 0.5, 0, 1, 0 ] );
	const AF = cArr( [ 1, 0, 0, 0, 0.5, 0, 1, 0 ] );
	const WORK = new Float64Array( 4 );
	const r = zla_porpvgrw.strided( 'upper', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );

	// WORK column 0 max for AF = max(|1|+0) = 1; column 1 max = max(|0.5|, |1|) = 1.
	approxEqual( WORK[ 0 ], 1.0, 1e-12, 'WORK[0]' );
	approxEqual( WORK[ 1 ], 1.0, 1e-12, 'WORK[1]' );

	// A column maxes (n+i) at WORK[2..3]
	approxEqual( WORK[ 2 ], 1.0, 1e-12, 'WORK[2]' );
	approxEqual( WORK[ 3 ], 1.0, 1e-12, 'WORK[3]' );
});

test( 'strided lower 2x2 trivial (rpvgrw=1)', function t() {
	const A = cArr( [ 1, 0, 0.5, 0, 0, 0, 1, 0 ] );
	const AF = cArr( [ 1, 0, 0.5, 0, 0, 0, 1, 0 ] );
	const WORK = new Float64Array( 4 );
	const r = zla_porpvgrw.strided( 'lower', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
});

test( 'strided upper rpvgrw < 1 (factor grows)', function t() {
	// A column 0 max = 1, AF column 0 max = 2 → 0.5
	const A = cArr( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const AF = cArr( [ 2, 0, 0, 0, 0, 0, 1, 0 ] );
	const WORK = new Float64Array( 4 );
	const r = zla_porpvgrw.strided( 'upper', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 0.5, 1e-12, 'r' );
});

test( 'strided lower rpvgrw < 1 (factor grows)', function t() {
	const A = cArr( [ 1, 0, 0, 0, 0, 0, 1, 0 ] );
	const AF = cArr( [ 2, 0, 0, 0, 0, 0, 1, 0 ] );
	const WORK = new Float64Array( 4 );
	const r = zla_porpvgrw.strided( 'lower', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );
	approxEqual( r, 0.5, 1e-12, 'r' );
});

test( 'strided complex magnitudes use CABS1', function t() {
	// A[0,0] = 1+1i → CABS1=2; AF[0,0] = 1+1i → CABS1=2
	const A = cArr( [ 1, 1 ] );
	const AF = cArr( [ 1, 1 ] );
	const WORK = new Float64Array( 2 );
	const r = zla_porpvgrw.strided( 'upper', 1, A, 1, 1, 0, AF, 1, 1, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
	approxEqual( WORK[ 0 ], 2.0, 1e-12, 'WORK[0]' );
	approxEqual( WORK[ 1 ], 2.0, 1e-12, 'WORK[1]' );
});

test( 'strided umax=0 column is skipped', function t() {
	// A column 0 has zero, AF column 0 has zero → no division. Other columns determine result.
	const A = cArr( [ 0, 0, 0, 0, 0, 0, 1, 0 ] );
	const AF = cArr( [ 0, 0, 0, 0, 0, 0, 2, 0 ] );
	const WORK = new Float64Array( 4 );
	const r = zla_porpvgrw.strided( 'upper', 2, A, 1, 2, 0, AF, 1, 2, 0, WORK, 1, 0 );

	// Column 0 skipped (umax=0). Column 1: amax=1, umax=2 → 0.5.
	approxEqual( r, 0.5, 1e-12, 'r' );
});

test( 'strided lower 3x3 with strides', function t() {
	// Verify stride and offset handling.
	const N = 3;

	// Identity: A=AF=I. Each column max of A and AF = 1.
	const Aflat = new Float64Array( 2 * N * N );
	const AFflat = new Float64Array( 2 * N * N );
	Aflat[ 0 ] = 1; Aflat[ 8 ] = 1; Aflat[ 16 ] = 1;
	AFflat[ 0 ] = 1; AFflat[ 8 ] = 1; AFflat[ 16 ] = 1;
	const A = new Complex128Array( Aflat.buffer );
	const AF = new Complex128Array( AFflat.buffer );
	const WORK = new Float64Array( 2 * N );
	const r = zla_porpvgrw.strided( 'lower', N, A, 1, N, 0, AF, 1, N, 0, WORK, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'r' );
});


// FIXTURE CASES //

var NMAX = 4;

/**
* Builds an `NMAX`-by-`NMAX` column-major complex matrix from 1-based `[ row, col, re, im ]` entries.
*
* @private
* @param {Array} entries - matrix entries
* @returns {Complex128Array} matrix
*/
function buildMatrix( entries ) {
	var view;
	var M;
	var e;
	var k;
	var i;
	M = new Complex128Array( NMAX * NMAX );
	view = new Float64Array( M.buffer );
	for ( k = 0; k < entries.length; k++ ) {
		e = entries[ k ];
		i = 2 * ( ( e[ 0 ] - 1 ) + ( ( e[ 1 ] - 1 ) * NMAX ) );
		view[ i ] = e[ 2 ];
		view[ i + 1 ] = e[ 3 ];
	}
	return M;
}

// Inputs replicate `test/fortran/test_zla_porpvgrw.f90`; `af: 'potrf'` means AF = chol(A) via zpotrf.
var UPPER3 = [ [ 1, 1, 4, 0 ], [ 1, 2, 2, 1 ], [ 1, 3, -2, 0.5 ], [ 2, 2, 5, 0 ], [ 2, 3, 1, 0.3 ], [ 3, 3, 14, 0 ] ];
var LOWER3 = [ [ 1, 1, 4, 0 ], [ 2, 1, 2, -1 ], [ 3, 1, -2, -0.5 ], [ 2, 2, 5, 0 ], [ 3, 2, 1, -0.3 ], [ 3, 3, 14, 0 ] ];
var CASES = [
	{ fx: fxUpper3x3, uplo: 'upper', ncols: 3, a: UPPER3, af: 'potrf' },
	{ fx: fxLower3x3, uplo: 'lower', ncols: 3, a: LOWER3, af: 'potrf' },

	// ncols=0: the Fortran program passes the arrays left over from case 2.
	{ fx: fxNcols0, uplo: 'upper', ncols: 0, a: LOWER3, af: 'potrf-lower' },
	{ fx: fxNcols1Upper, uplo: 'upper', ncols: 1, a: [ [ 1, 1, 9, 0 ] ], af: [ [ 1, 1, 3, 0 ] ] },
	{ fx: fxNcols1Lower, uplo: 'lower', ncols: 1, a: [ [ 1, 1, 9, 0 ] ], af: [ [ 1, 1, 3, 0 ] ] },
	{ fx: fxUpper4x4, uplo: 'upper', ncols: 4, a: [ [ 1, 1, 10, 0 ], [ 1, 2, 1, 0.5 ], [ 1, 3, 2, -0.3 ], [ 1, 4, 0.5, 0.1 ], [ 2, 2, 10, 0 ], [ 2, 3, 1, 0.2 ], [ 2, 4, 1.5, -0.4 ], [ 3, 3, 10, 0 ], [ 3, 4, 2, 0.7 ], [ 4, 4, 10, 0 ] ], af: 'potrf' },
	{ fx: fxLower4x4, uplo: 'lower', ncols: 4, a: [ [ 1, 1, 10, 0 ], [ 2, 1, 1, -0.5 ], [ 3, 1, 2, 0.3 ], [ 4, 1, 0.5, -0.1 ], [ 2, 2, 10, 0 ], [ 3, 2, 1, -0.2 ], [ 4, 2, 1.5, 0.4 ], [ 3, 3, 10, 0 ], [ 4, 3, 2, -0.7 ], [ 4, 4, 10, 0 ] ], af: 'potrf' },
	{ fx: fxUpperZeroCol, uplo: 'upper', ncols: 3, a: [ [ 1, 1, 4, 0 ], [ 1, 2, 2, 1 ], [ 1, 3, 1, 0.5 ], [ 2, 2, 5, 0 ], [ 2, 3, 3, -0.2 ], [ 3, 3, 7, 0 ] ], af: [ [ 1, 1, 2, 0 ], [ 1, 2, 1, 0.5 ], [ 1, 3, 0.5, 0.3 ], [ 3, 3, 2.5, 0 ] ] },
	{ fx: fxUpperRpvgrwLt1, uplo: 'upper', ncols: 3, a: [ [ 1, 1, 2, 0 ], [ 1, 2, 1, 0.1 ], [ 1, 3, 0.5, 0.2 ], [ 2, 2, 3, 0 ], [ 2, 3, 1, -0.1 ], [ 3, 3, 4, 0 ] ], af: [ [ 1, 1, 4, 0 ], [ 1, 2, 2, 0.3 ], [ 1, 3, 1, -0.5 ], [ 2, 2, 6, 0 ], [ 2, 3, 3, 0.4 ], [ 3, 3, 8, 0 ] ] },
	{ fx: fxLowerRpvgrwLt1, uplo: 'lower', ncols: 3, a: [ [ 1, 1, 2, 0 ], [ 2, 1, 1, -0.1 ], [ 3, 1, 0.5, -0.2 ], [ 2, 2, 3, 0 ], [ 3, 2, 1, 0.1 ], [ 3, 3, 4, 0 ] ], af: [ [ 1, 1, 4, 0 ], [ 2, 1, 2, -0.3 ], [ 3, 1, 1, 0.5 ], [ 2, 2, 6, 0 ], [ 3, 2, 3, -0.4 ], [ 3, 3, 8, 0 ] ] },
	{ fx: fxLowerZeroCol, uplo: 'lower', ncols: 3, a: [ [ 1, 1, 4, 0 ], [ 2, 1, 2, -1 ], [ 3, 1, 1, -0.5 ], [ 2, 2, 5, 0 ], [ 3, 2, 3, 0.2 ], [ 3, 3, 7, 0 ] ], af: [ [ 1, 1, 2, 0 ], [ 2, 1, 1, -0.5 ], [ 3, 1, 0.5, 0.3 ], [ 3, 3, 2.5, 0 ] ] }
];

CASES.forEach( function each( tc ) {
	test( 'strided matches fixture: ' + tc.fx.name, function t() {
		var WORK;
		var info;
		var AF;
		var A;
		var r;
		var i;
		A = buildMatrix( tc.a );
		if ( typeof tc.af === 'string' ) {
			AF = buildMatrix( tc.a );
			info = zpotrf( ( tc.af === 'potrf-lower' ) ? 'lower' : tc.uplo, ( tc.af === 'potrf-lower' ) ? 3 : tc.ncols, AF, 1, NMAX, 0 );
			assert.strictEqual( info, 0, 'zpotrf info' );
		} else {
			AF = buildMatrix( tc.af );
		}
		WORK = new Float64Array( 2 * NMAX );
		r = zla_porpvgrw.strided( tc.uplo, tc.ncols, A, 1, NMAX, 0, AF, 1, NMAX, 0, WORK, 1, 0 );
		approxEqual( r, tc.fx.result, 1e-14, 'result' );
		if ( tc.fx.work ) {
			for ( i = 0; i < tc.fx.work.length; i++ ) {
				approxEqual( WORK[ i ], tc.fx.work[ i ], 1e-14, 'WORK[' + i + ']' );
			}
		}
	});
});
