/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlatps from './../lib/strided.js';

import fxUpperNNonunit from './fixtures/upper_n_nonunit.json' with { type: 'json' };
import fxLowerNNonunit from './fixtures/lower_n_nonunit.json' with { type: 'json' };
import fxUpperTNonunit from './fixtures/upper_t_nonunit.json' with { type: 'json' };
import fxLowerTNonunit from './fixtures/lower_t_nonunit.json' with { type: 'json' };
import fxUpperNUnit from './fixtures/upper_n_unit.json' with { type: 'json' };
import fxLowerTUnit from './fixtures/lower_t_unit.json' with { type: 'json' };
import fxUpperNNorminY from './fixtures/upper_n_normin_y.json' with { type: 'json' };
import fxIdentity from './fixtures/identity.json' with { type: 'json' };
import fxNZero from './fixtures/n_zero.json' with { type: 'json' };
import fxNOne from './fixtures/n_one.json' with { type: 'json' };
import battery from './fixtures/battery.json' with { type: 'json' };


// VARIABLES //

const TOL = 1e-10;
const BIG_SENTINEL = 4.9896007738368e+291; // 2^969, half of BIGNUM


// FUNCTIONS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

function arraysClose( got, expected, tol ) {
	let i;
	if ( got.length !== expected.length ) {
		return false;
	}
	for ( i = 0; i < expected.length; i++ ) {
		if ( !close( got[ i ], expected[ i ], tol ) ) {
			return false;
		}
	}
	return true;
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof dlatps, 'function', 'main export is a function' );
});

test( 'dlatps.strided: upper, no-transpose, non-unit (3x3)', function t() {
	const AP = new Float64Array( [ 2.0, 1.0, 3.0, 1.0, 2.0, 4.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperNNonunit.info );
	assert.ok( close( scale[ 0 ], fxUpperNNonunit.scale, TOL ), 'scale matches' );
	assert.ok( arraysClose( x, fxUpperNNonunit.x, TOL ), 'x matches' );
	assert.ok( arraysClose( CNORM, fxUpperNNonunit.cnorm, TOL ), 'cnorm matches' );
});

test( 'dlatps.strided: lower, no-transpose, non-unit (3x3)', function t() {
	const AP = new Float64Array( [ 2.0, 1.0, 1.0, 3.0, 2.0, 4.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'lower', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerNNonunit.info );
	assert.ok( close( scale[ 0 ], fxLowerNNonunit.scale, TOL ), 'scale matches' );
	assert.ok( arraysClose( x, fxLowerNNonunit.x, TOL ), 'x matches' );
	assert.ok( arraysClose( CNORM, fxLowerNNonunit.cnorm, TOL ), 'cnorm matches' );
});

test( 'dlatps.strided: upper, transpose, non-unit (3x3)', function t() {
	const AP = new Float64Array( [ 2.0, 1.0, 3.0, 1.0, 2.0, 4.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperTNonunit.info );
	assert.ok( close( scale[ 0 ], fxUpperTNonunit.scale, TOL ), 'scale matches' );
	assert.ok( arraysClose( x, fxUpperTNonunit.x, TOL ), 'x matches' );
});

test( 'dlatps.strided: lower, transpose, non-unit (3x3)', function t() {
	const AP = new Float64Array( [ 2.0, 1.0, 1.0, 3.0, 2.0, 4.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'lower', 'transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerTNonunit.info );
	assert.ok( close( scale[ 0 ], fxLowerTNonunit.scale, TOL ), 'scale matches' );
	assert.ok( arraysClose( x, fxLowerTNonunit.x, TOL ), 'x matches' );
});

test( 'dlatps.strided: upper, no-transpose, unit diagonal (3x3)', function t() {
	const AP = new Float64Array( [ 99.0, 1.0, 99.0, 1.0, 2.0, 99.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'no-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperNUnit.info );
	assert.ok( close( scale[ 0 ], fxUpperNUnit.scale, TOL ), 'scale matches' );
	assert.ok( arraysClose( x, fxUpperNUnit.x, TOL ), 'x matches' );
});

test( 'dlatps.strided: lower, transpose, unit diagonal (3x3)', function t() {
	const AP = new Float64Array( [ 99.0, 1.0, 2.0, 99.0, 3.0, 99.0 ] );
	const x = new Float64Array( [ 6.0, 5.0, 4.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'lower', 'transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxLowerTUnit.info );
	assert.ok( close( scale[ 0 ], fxLowerTUnit.scale, TOL ), 'scale matches' );
	assert.ok( arraysClose( x, fxLowerTUnit.x, TOL ), 'x matches' );
});

test( 'dlatps.strided: upper, no-transpose, non-unit, normin=yes (4x4)', function t() {
	const AP = new Float64Array( [ 3.0, 1.0, 4.0, 2.0, 1.0, 2.0, 1.0, 2.0, 1.0, 5.0 ] );
	const x = new Float64Array( [ 1.0, 1.0, 1.0, 1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( [ 0.0, 1.0, 3.0, 4.0 ] );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'yes', 4, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxUpperNNorminY.info );
	assert.ok( close( scale[ 0 ], fxUpperNNorminY.scale, TOL ), 'scale matches' );
	assert.ok( arraysClose( x, fxUpperNNorminY.x, TOL ), 'x matches' );
});

test( 'dlatps.strided: identity matrix passes through unchanged', function t() {
	const AP = new Float64Array( [ 1.0, 0.0, 1.0, 0.0, 0.0, 1.0 ] );
	const x = new Float64Array( [ 7.0, 8.0, 9.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxIdentity.info );
	assert.ok( close( scale[ 0 ], fxIdentity.scale, TOL ), 'scale matches' );
	assert.ok( arraysClose( x, fxIdentity.x, TOL ), 'x matches' );
});

test( 'dlatps.strided: N=0 quick return', function t() {
	const AP = new Float64Array( 1 );
	const x = new Float64Array( 1 );
	const scale = new Float64Array( [ 0.0 ] );
	const CNORM = new Float64Array( 1 );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'no', 0, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxNZero.info );
	assert.strictEqual( scale[ 0 ], 1.0, 'scale is set to 1' );
});

test( 'dlatps.strided: N=1', function t() {
	const AP = new Float64Array( [ 5.0 ] );
	const x = new Float64Array( [ 10.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 1 );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'no', 1, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, fxNOne.info );
	assert.ok( close( scale[ 0 ], fxNOne.scale, TOL ), 'scale matches' );
	assert.ok( arraysClose( x, fxNOne.x, TOL ), 'x matches' );
});

test( 'dlatps.strided: lower, no-transpose, unit diagonal (3x3)', function t() {
	const AP = new Float64Array( [ 99.0, 1.0, 2.0, 99.0, 3.0, 99.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'lower', 'no-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 1.0 );
	// L*x = b => x1 = 1, x2 = 2 - 1*1 = 1, x3 = 3 - 2*1 - 3*1 = -2
	assert.ok( close( x[ 0 ], 1.0, TOL ) );
	assert.ok( close( x[ 1 ], 1.0, TOL ) );
	assert.ok( close( x[ 2 ], -2.0, TOL ) );
});

test( 'dlatps.strided: upper, transpose, unit diagonal (3x3)', function t() {
	const AP = new Float64Array( [ 99.0, 1.0, 99.0, 1.0, 2.0, 99.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( scale[ 0 ], 1.0 );
	// U^T*x = b => x1 = 1, x2 = 2 - 1*1 = 1, x3 = 3 - 1*1 - 2*1 = 0
	assert.ok( close( x[ 0 ], 1.0, TOL ) );
	assert.ok( close( x[ 1 ], 1.0, TOL ) );
	assert.ok( close( x[ 2 ], 0.0, TOL ) );
});

test( 'dlatps.strided: near-overflow triggers careful path (tiny diagonal)', function t() {
	// Very small diagonal forces careful solve path.
	const AP = new Float64Array( [ 1.0e-300, 1.0, 1.0e-300, 0.5, 1.0, 1.0e-300 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	// scale is reduced to keep x finite
	assert.ok( scale[ 0 ] >= 0, 'scale is non-negative' );
	assert.ok( isFinite( x[ 0 ] ) && isFinite( x[ 1 ] ) && isFinite( x[ 2 ] ), 'x is finite' );
});

test( 'dlatps.strided: large CNORM triggers tscal scaling', function t() {
	// Force the CNORM scaling branch via huge off-diagonal.
	const AP = new Float64Array( [ 2.0, 1.0e308, 3.0, 1.0e308, 1.0e308, 4.0 ] );
	const x = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( x[ 0 ] ) && isFinite( x[ 1 ] ) && isFinite( x[ 2 ] ), 'x is finite' );
});

test( 'dlatps.strided: lower, transpose, non-unit careful path (tiny diagonal)', function t() {
	const AP = new Float64Array( [ 1.0e-300, 1.0, 0.5, 1.0e-300, 1.0, 1.0e-300 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'lower', 'transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( x[ 0 ] ) && isFinite( x[ 1 ] ) && isFinite( x[ 2 ] ), 'x is finite' );
});

test( 'dlatps.strided: zero-diagonal forces unit-vector substitution', function t() {
	// Zero on diagonal: tjj == 0 path sets x to e_j and scale to 0.
	const AP = new Float64Array( [ 0.0, 1.0, 1.0 ] );
	const x = new Float64Array( [ 1.0, 1.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 2 );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'no', 2, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	// The zero diagonal triggers the singular branch -> scale = 0
	assert.strictEqual( scale[ 0 ], 0.0, 'scale set to 0 for singular column' );
});

test( 'dlatps.strided: huge initial xmax triggers pre-scaling', function t() {
	// xmax > BIGNUM forces dscal of x prior to careful solve.
	const AP = new Float64Array( [ 1.0e-300, 1.0e-300, 1.0e-300 ] );
	const x = new Float64Array( [ 1.0e308, 1.0e308 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 2 );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'no', 2, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( x[ 0 ] ) && isFinite( x[ 1 ] ), 'x is finite after pre-scaling' );
});

test( 'dlatps.strided: unit upper, careful path (huge off-diagonal)', function t() {
	// Unit diagonal + huge off-diagonal forces grow * tscal <= SMLNUM
	const AP = new Float64Array( [ 99.0, 1.0e150, 99.0, 1.0e150, 1.0e150, 99.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'no-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( x[ 0 ] ) && isFinite( x[ 1 ] ) && isFinite( x[ 2 ] ), 'x is finite' );
});

test( 'dlatps.strided: unit lower, careful path (huge off-diagonal)', function t() {
	const AP = new Float64Array( [ 99.0, 1.0e150, 1.0e150, 99.0, 1.0e150, 99.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'lower', 'no-transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( x[ 0 ] ) && isFinite( x[ 1 ] ) && isFinite( x[ 2 ] ), 'x is finite' );
});

test( 'dlatps.strided: unit upper transpose, careful path', function t() {
	const AP = new Float64Array( [ 99.0, 1.0e150, 99.0, 1.0e150, 1.0e150, 99.0 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'transpose', 'unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( x[ 0 ] ) && isFinite( x[ 1 ] ) && isFinite( x[ 2 ] ), 'x is finite' );
});

test( 'dlatps.strided: huge x on careful path forces per-step rec scaling', function t() {
	// Tiny diagonal + huge x forces xj > tjj*BIGNUM branch.
	const AP = new Float64Array( [ 1.0e-200, 1.0, 1.0e-200, 1.0, 1.0, 1.0e-200 ] );
	const x = new Float64Array( [ 1.0e150, 1.0e150, 1.0e150 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'no-transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( x[ 0 ] ) && isFinite( x[ 1 ] ) && isFinite( x[ 2 ] ), 'x is finite' );
});

test( 'dlatps.strided: upper transpose careful path (tiny diagonal)', function t() {
	const AP = new Float64Array( [ 1.0e-300, 1.0, 1.0e-300, 0.5, 1.0, 1.0e-300 ] );
	const x = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 3 );
	const info = dlatps( 'upper', 'transpose', 'non-unit', 'no', 3, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( isFinite( x[ 0 ] ) && isFinite( x[ 1 ] ) && isFinite( x[ 2 ] ), 'x is finite' );
});

test( 'dlatps.strided: zero diagonal in transpose path forces e_j', function t() {
	// Zero on diagonal + transpose triggers tjj == 0 branch in transpose code.
	const AP = new Float64Array( [ 1.0, 1.0, 0.0 ] );
	const x = new Float64Array( [ 2.0, 3.0 ] );
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( 2 );
	const info = dlatps( 'upper', 'transpose', 'non-unit', 'no', 2, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.strictEqual( info, 0 );
	// One column has zero diagonal — algorithm sets x to e_j, scale = 0.
	assert.strictEqual( scale[ 0 ], 0.0 );
});

test( 'dlatps.strided: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		dlatps( 'invalid', 'no-transpose', 'non-unit', 'no', 1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'dlatps.strided: throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		dlatps( 'upper', 'bad', 'non-unit', 'no', 1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'dlatps.strided: throws TypeError for invalid diag', function t() {
	assert.throws( function throws() {
		dlatps( 'upper', 'no-transpose', 'bad', 'no', 1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, TypeError );
});

test( 'dlatps.strided: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dlatps( 'upper', 'no-transpose', 'non-unit', 'no', -1, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), 1, 0 );
	}, RangeError );
});


// Regression: the growth-bound loop for the non-transposed, non-unit solve
// left early (Fortran `GO TO`) but then still applied `grow = xbnd`, so a
// solution that would overflow was routed to the unscaled fast path and
// returned NaN with scale = 1 (see test/harness/LEARNINGS.md, 2026-11-18).
function stressEntry( i, j ) {
	if ( i === j ) {
		return 2.0;
	}
	return 1.0e40 * ( ( ( i + ( 2 * j ) ) % 5 ) - 1.5 );
}

function stressSolve( uplo, trans, diag ) {
	const N = 12;
	let p = 0;
	let i, j;
	const AP = new Float64Array( ( N * ( N + 1 ) ) / 2 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			if ( ( uplo === 'upper' ) ? i <= j : i >= j ) {
				AP[ p ] = stressEntry( i, j );
				p += 1;
			}
		}
	}
	const x = new Float64Array( N );
	for ( i = 0; i < N; i++ ) {
		x[ i ] = 1.0;
	}
	const scale = new Float64Array( 1 );
	const CNORM = new Float64Array( N );
	dlatps( uplo, trans, diag, 'no', N, AP, 1, 0, x, 1, 0, scale, CNORM, 1, 0 );
	assert.ok( scale[ 0 ] > 0.0 && scale[ 0 ] < 1.0, uplo + ' ' + trans + ' ' + diag + ': solution was rescaled (scale = ' + scale[ 0 ] + ')' );
	for ( i = 0; i < N; i++ ) {
		assert.ok( Number.isFinite( x[ i ] ), uplo + ' ' + trans + ' ' + diag + ': x[' + i + '] is finite (got ' + x[ i ] + ')' );
	}
}

test( 'dlatps: no-transpose non-unit solve rescales instead of overflowing (upper)', function t() {
	stressSolve( 'upper', 'no-transpose', 'non-unit' );
});

test( 'dlatps: no-transpose non-unit solve rescales instead of overflowing (lower)', function t() {
	stressSolve( 'lower', 'no-transpose', 'non-unit' );
});

test( 'dlatps: every trans x diag x uplo solve rescales instead of overflowing (careful path)', function t() {
	const TRANS = [ 'no-transpose', 'transpose' ];
	const UPLO = [ 'upper', 'lower' ];
	const DIAG = [ 'non-unit', 'unit' ];
	TRANS.forEach( function eachTrans( trans ) {
		UPLO.forEach( function eachUplo( uplo ) {
			DIAG.forEach( function eachDiag( diag ) {
				stressSolve( uplo, trans, diag );
			});
		});
	});
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every UPLO x TRANS x DIAG x NORMIN, inputs
// from ten families (well conditioned, diagonal below SMLNUM, small diagonal
// with a huge right-hand side, column norms above BIGNUM with and without a
// huge diagonal, one zero diagonal at each end and in the middle, log-uniform
// magnitudes, large off-diagonals, off-diagonals near BIGNUM / N), cases found
// by mutating base.js, and the reference outputs x, scale and CNORM
// (`test/fortran/test_dlatps.f90`), which the JS matches bit for bit (the same
// operations in the same order). Each case runs twice: unit strides with NaN
// past the packed matrix and a sentinel tail past x and CNORM, and a strided,
// offset layout (NaN between the packed entries) that must agree with the
// first bit for bit. Its sentinel is near BIGNUM, so a read past the end of x
// (an `idamax` count one long) changes the scaling and the result.

/**
* Solves one battery case in a given layout.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout (`pad`, `sx`, `ox`, `sc`, `oc`, `sa`, `oa`, `fill`)
* @returns {Object} results
*/
function solveBattery( tc, lay ) {
	const N = tc.N;
	const len = tc.AP.length;
	const AP = new Float64Array( lay.oa + ( lay.sa * len ) + lay.pad );
	const x = new Float64Array( lay.ox + ( lay.sx * N ) + lay.pad );
	const CNORM = new Float64Array( lay.oc + ( lay.sc * N ) + lay.pad );
	const scale = new Float64Array([ -1.0 ]);
	let info;
	let k;
	let j;
	AP.fill( NaN );
	x.fill( lay.fill );
	CNORM.fill( lay.fill );
	for ( k = 0; k < len; k++ ) {
		AP[ lay.oa + ( k * lay.sa ) ] = tc.AP[ k ];
	}
	for ( j = 0; j < N; j++ ) {
		x[ lay.ox + ( j * lay.sx ) ] = tc.x0[ j ];
		CNORM[ lay.oc + ( j * lay.sc ) ] = tc.cnorm0[ j ];
	}
	info = dlatps( ( tc.uplo === 'U' ) ? 'upper' : 'lower', ( tc.trans === 'N' ) ? 'no-transpose' : 'transpose', ( tc.diag === 'N' ) ? 'non-unit' : 'unit', ( tc.normin === 'N' ) ? 'no' : 'yes', N, AP, lay.sa, lay.oa, x, lay.sx, lay.ox, scale, CNORM, lay.sc, lay.oc );
	return {
		'info': info,
		'scale': scale[ 0 ],
		'x': x,
		'CNORM': CNORM
	};
}

/**
* Returns the entries of a strided vector, and asserts that every other slot still holds the sentinel.
*
* @private
* @param {Float64Array} v - buffer
* @param {NonNegativeInteger} N - length
* @param {PositiveInteger} s - stride
* @param {NonNegativeInteger} o - offset
* @param {number} fill - sentinel
* @param {string} msg - message
* @returns {Array} entries
*/
function gather( v, N, s, o, fill, msg ) {
	const out = [];
	let i;
	for ( i = 0; i < v.length; i++ ) {
		if ( i >= o && ( i - o ) % s === 0 && ( i - o ) / s < N ) {
			out.push( v[ i ] );
		} else {
			assert.ok( v[ i ] === fill, msg + ': slot ' + i + ' outside the vector was written (' + v[ i ] + ')' );
		}
	}
	return out;
}

test( 'dlatps.strided: reference battery (x, scale, CNORM; sentinels; layout invariance)', function t() {
	const unit = {
		'pad': 3,
		'sx': 1,
		'ox': 0,
		'sc': 1,
		'oc': 0,
		'sa': 1,
		'oa': 0,
		'fill': 4096.0
	};
	let other;
	let base;
	let tc;
	let xs;
	let cs;
	let k;
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		base = solveBattery( tc, unit );
		assert.equal( base.info, 0, tc.name + ': info' );
		assert.ok( Object.is( base.scale, tc.scale ), tc.name + ': scale expected ' + tc.scale + ', got ' + base.scale );
		xs = gather( base.x, tc.N, 1, 0, 4096.0, tc.name + ': x' );
		cs = gather( base.CNORM, tc.N, 1, 0, 4096.0, tc.name + ': CNORM' );
		assert.deepStrictEqual( xs, tc.x, tc.name + ': x' );
		assert.deepStrictEqual( cs, tc.cnorm, tc.name + ': CNORM' );
		other = solveBattery( tc, {
			'pad': 2,
			'sx': 2,
			'ox': 3,
			'sc': 3,
			'oc': 1,
			'sa': 2,
			'oa': 3,
			'fill': BIG_SENTINEL
		});
		assert.ok( Object.is( other.scale, base.scale ), tc.name + ': strided scale' );
		assert.deepStrictEqual( gather( other.x, tc.N, 2, 3, BIG_SENTINEL, tc.name + ': strided x' ), xs, tc.name + ': strided x' );
		assert.deepStrictEqual( gather( other.CNORM, tc.N, 3, 1, BIG_SENTINEL, tc.name + ': strided CNORM' ), cs, tc.name + ': strided CNORM' );
	}
});

/**
* Returns a column-major N-by-N triangle: well scaled, or with a tiny diagonal and large off-diagonal entries, so that the solve must rescale.
*/
function negStrideTriangle( uplo, N, tiny ) {
	const A = new Float64Array( N * N );
	let s = 7;
	let i, j, v;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			s = ( s * 48271 ) % 2147483647;
			v = ( ( s / 2147483647 ) * 2.0 ) - 1.0;
			if ( i === j ) {
				A[ i + ( j * N ) ] = ( tiny ) ? 1e-150 * ( 1 + i ) : 2.0 + v;
			} else if ( ( uplo === 'upper' ) ? ( i < j ) : ( i > j ) ) {
				A[ i + ( j * N ) ] = ( tiny ) ? v * 1e10 : v;
			}
		}
	}
	return A;
}

/**
* Stores the rows of a column-major matrix (R rows, C columns) in reverse order, for a negative row stride.
*/
function reverseRows( A, R, C ) {
	const out = new Float64Array( A.length );
	let i, j;
	for ( j = 0; j < C; j++ ) {
		for ( i = 0; i < R; i++ ) {
			out[ ( R - 1 - i ) + ( j * R ) ] = A[ i + ( j * R ) ];
		}
	}
	return out;
}

test( 'dlatps: a negative packed stride gives the same x, scale and CNORM as a positive one (ticket 0044)', function t() {
	const N = 4;
	[ 'upper', 'lower' ].forEach( function eachUplo( uplo ) {
		[ 'no-transpose', 'transpose' ].forEach( function eachTrans( trans ) {
			[ false, true ].forEach( function eachScaling( tiny ) {
				check( uplo, trans, tiny );
			});
		});
	});

	function check( uplo, trans, tiny ) {
		const A = negStrideTriangle( uplo, N, tiny );
		const AP = [];
		let i, j;
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < N; i++ ) {
				if ( ( uplo === 'upper' ) ? ( i <= j ) : ( i >= j ) ) {
					AP.push( A[ i + ( j * N ) ] );
				}
			}
		}
		const len = AP.length;
		const pos = run( AP, 1, 0 );
		const neg = run( reverseRows( AP, len, 1 ), -1, len - 1 );
		assert.deepStrictEqual( neg, pos, uplo + ' ' + trans + ( ( tiny ) ? ' rescaled' : '' ) );

		function run( Am, s1, o ) {
			const x = new Float64Array( [ 1, -2, 3, -4 ] );
			const scale = new Float64Array( 1 );
			const CNORM = new Float64Array( N );
			dlatps( uplo, trans, 'non-unit', 'no', N, new Float64Array( Am ), s1, o, x, 1, 0, scale, CNORM, 1, 0 );
			return [ Array.from( x ), scale[ 0 ], Array.from( CNORM ) ];
		}
	}
});
