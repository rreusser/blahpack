/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zpptrf from './../../zpptrf/lib/strided.js';
import zlanhp from './../../zlanhp/lib/strided.js';
import zppcon from './../lib/strided.js';
import upper3x3 from './fixtures/upper_3x3.json' with { type: 'json' };
import lower3x3 from './fixtures/lower_3x3.json' with { type: 'json' };
import identity from './fixtures/identity.json' with { type: 'json' };
import nZero from './fixtures/n_zero.json' with { type: 'json' };
import anormZero from './fixtures/anorm_zero.json' with { type: 'json' };
import upper4x4 from './fixtures/4x4_upper.json' with { type: 'json' };
import lower4x4 from './fixtures/4x4_lower.json' with { type: 'json' };
import nOne from './fixtures/n_one.json' with { type: 'json' };


// HELPERS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

// 1-norm of a Hermitian N-by-N matrix in upper packed storage (Complex128Array).
function packedNorm1HermUpper( AP, N ) {
	const v = reinterpret( AP, 0 );
	let maxs = 0.0;
	let s, i, j, k;
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i <= j; i++ ) {
			k = ( ( ( j * ( j + 1 ) ) / 2 ) + i ) * 2;
			s += Math.sqrt( ( v[ k ] * v[ k ] ) + ( v[ k + 1 ] * v[ k + 1 ] ) );
		}
		for ( i = j + 1; i < N; i++ ) {
			k = ( ( ( i * ( i + 1 ) ) / 2 ) + j ) * 2;
			s += Math.sqrt( ( v[ k ] * v[ k ] ) + ( v[ k + 1 ] * v[ k + 1 ] ) );
		}
		if ( s > maxs ) {
			maxs = s;
		}
	}
	return maxs;
}

// 1-norm of a Hermitian N-by-N matrix in lower packed storage.
function packedNorm1HermLower( AP, N ) {
	const v = reinterpret( AP, 0 );
	let maxs = 0.0;
	let s, i, j, k;
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	for ( j = 0; j < N; j++ ) {
		s = 0.0;
		for ( i = 0; i < j; i++ ) {
			k = lp( j, i ) * 2;
			s += Math.sqrt( ( v[ k ] * v[ k ] ) + ( v[ k + 1 ] * v[ k + 1 ] ) );
		}
		for ( i = j; i < N; i++ ) {
			k = lp( i, j ) * 2;
			s += Math.sqrt( ( v[ k ] * v[ k ] ) + ( v[ k + 1 ] * v[ k + 1 ] ) );
		}
		if ( s > maxs ) {
			maxs = s;
		}
	}
	return maxs;
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zppcon, 'function', 'main export is a function' );
});

test( 'zppcon: throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		zppcon( 'invalid', 2, new Complex128Array( 3 ), 1, 0, 1.0, new Float64Array( 1 ), new Complex128Array( 4 ), 1, 0, new Float64Array( 2 ), 1, 0 );
	}, TypeError );
});

test( 'zppcon: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zppcon( 'upper', -1, new Complex128Array( 3 ), 1, 0, 1.0, new Float64Array( 1 ), new Complex128Array( 4 ), 1, 0, new Float64Array( 2 ), 1, 0 );
	}, RangeError );
});

test( 'zppcon: N=0 quick return', function t() {
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = zppcon( 'upper', 0, new Complex128Array( 0 ), 1, 0, 0.0, rcond, new Complex128Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0 );
	assert.strictEqual( info, nZero.info );
	assert.strictEqual( rcond[ 0 ], nZero.rcond );
});

test( 'zppcon: anorm=0 returns rcond=0 (upper)', function t() {
	const N = 3;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const info = zppcon( 'upper', N, AP, 1, 0, 0.0, rcond, new Complex128Array( 2 * N ), 1, 0, new Float64Array( N ), 1, 0 );
	assert.strictEqual( info, anormZero.info );
	assert.strictEqual( rcond[ 0 ], anormZero.rcond );
});

test( 'zppcon: identity 3x3 upper (rcond=1)', function t() {
	const N = 3;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	let i;
	for ( i = 0; i < N; i++ ) {
		v[ ( ( ( i * ( i + 1 ) ) / 2 ) + i ) * 2 ] = 1.0;
	}
	const anorm = packedNorm1HermUpper( AP, N );
	zpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0, new Float64Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'zppcon: identity 4x4 lower (rcond=1)', function t() {
	const N = 4;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	let i;
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	for ( i = 0; i < N; i++ ) {
		v[ lp( i, i ) * 2 ] = 1.0;
	}
	const anorm = packedNorm1HermLower( AP, N );
	zpptrf( 'lower', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zppcon( 'lower', N, AP, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0, new Float64Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-9 ) );
});

test( 'zppcon: real diagonal 4x4 upper', function t() {
	const N = 4;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	const diag = [ 4.0, 3.0, 2.0, 1.0 ];
	let i;
	for ( i = 0; i < N; i++ ) {
		v[ ( ( ( i * ( i + 1 ) ) / 2 ) + i ) * 2 ] = diag[ i ];
	}
	const anorm = packedNorm1HermUpper( AP, N );
	zpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0, new Float64Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'zppcon: real diagonal 4x4 lower', function t() {
	const N = 4;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	const diag = [ 4.0, 3.0, 2.0, 1.0 ];
	let i;
	function lp( ii, jj ) {
		return ( jj * ( ( 2 * N ) - jj - 1 ) / 2 ) + ii;
	}
	for ( i = 0; i < N; i++ ) {
		v[ lp( i, i ) * 2 ] = diag[ i ];
	}
	const anorm = packedNorm1HermLower( AP, N );
	zpptrf( 'lower', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zppcon( 'lower', N, AP, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0, new Float64Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 0.25, 1e-9 ) );
});

test( 'zppcon: HPD 3x3 upper with complex off-diagonals', function t() {
	// A = [[10, 2+i, 3-2i], [2-i, 8, 1+i], [3+2i, 1-i, 6]]
	const N = 3;
	const AP = new Complex128Array( new Float64Array([
		10, 0,
		2, 1,
		8, 0,
		3, -2,
		1, 1,
		6, 0
	]) );
	const anorm = packedNorm1HermUpper( AP, N );
	zpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0, new Float64Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'zppcon: HPD 3x3 lower with complex off-diagonals', function t() {
	const N = 3;
	const AP = new Complex128Array( new Float64Array([
		10, 0,
		2, -1,
		3, 2,
		8, 0,
		1, -1,
		6, 0
	]) );
	const anorm = packedNorm1HermLower( AP, N );
	zpptrf( 'lower', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zppcon( 'lower', N, AP, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0, new Float64Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'zppcon: HPD 4x4 upper', function t() {
	const N = 4;
	const AP = new Complex128Array( new Float64Array([
		20, 0,
		3, 1,
		15, 0,
		1, -2,
		2, 3,
		12, 0,
		4, 1,
		1, -1,
		3, 2,
		10, 0
	]) );
	const anorm = packedNorm1HermUpper( AP, N );
	zpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0, new Float64Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.1 && rcond[ 0 ] <= 1.0 );
});

test( 'zppcon: ill-conditioned (Hilbert-like real) 4x4 upper', function t() {
	const N = 4;
	const AP = new Complex128Array( ( N * ( N + 1 ) ) / 2 );
	const v = reinterpret( AP, 0 );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			v[ ( ( ( j * ( j + 1 ) ) / 2 ) + i ) * 2 ] = 1.0 / ( i + j + 1 );
		}
	}
	const anorm = packedNorm1HermUpper( AP, N );
	zpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Complex128Array( 2 * N ), 1, 0, new Float64Array( N ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] >= 0.0 && rcond[ 0 ] < 0.01, 'rcond should be small for Hilbert' );
});

test( 'zppcon: N=1 simple', function t() {
	const N = 1;
	const AP = new Complex128Array( 1 );
	const v = reinterpret( AP, 0 );
	v[ 0 ] = 9.0;
	const anorm = 9.0;
	zpptrf( 'upper', N, AP, 1, 0 );
	const rcond = new Float64Array( 1 );
	const info = zppcon( 'upper', N, AP, 1, 0, anorm, rcond, new Complex128Array( 2 ), 1, 0, new Float64Array( 1 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( close( rcond[ 0 ], 1.0, 1e-12 ) );
});

test( 'zppcon: estimate overflow on a later iteration bails out with rcond=0 (GO TO 20)', function t() {
	var rcond;
	var info;
	var AP;
	var a;

	// Packed Cholesky factor diag(1,a): the first solve yields |x| ~ 0.5/a^2 < 1/SMLNUM, the second yields ~1/a^2 > 1/SMLNUM, so the estimator bails with a nonzero EST; the reference leaves RCOND = 0:
	a = 1.2e-154;
	AP = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, a, 0.0 ] );
	rcond = new Float64Array( 1 );
	info = zppcon( 'upper', 2, AP, 1, 0, 1.0, rcond, new Complex128Array( 4 ), 1, 0, new Float64Array( 2 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
	info = zppcon( 'lower', 2, AP, 1, 0, 1.0, rcond, new Complex128Array( 4 ), 1, 0, new Float64Array( 2 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});


// FIXTURE CASES //

// Inputs mirror test/fortran/test_zppcon.f90: `anorm` is `zlanhp('1', ...)` of the unfactored matrix (or a literal), and `AP` is factored with `zpptrf` unless `factor` is false.
const FIXTURE_CASES = [
	{ 'tc': upper3x3, 'uplo': 'upper', 'N': 3, 'ap': [ 4, 0, 1, 1, 3, 0, 0, 0, 1, 0, 2, 0 ], 'anorm': null },
	{ 'tc': lower3x3, 'uplo': 'lower', 'N': 3, 'ap': [ 4, 0, 1, -1, 0, 0, 3, 0, 1, 0, 2, 0 ], 'anorm': null },
	{ 'tc': identity, 'uplo': 'upper', 'N': 3, 'ap': [ 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0 ], 'anorm': null },
	{ 'tc': nZero, 'uplo': 'upper', 'N': 0, 'ap': [], 'anorm': 0.0 },
	{ 'tc': anormZero, 'uplo': 'upper', 'N': 3, 'ap': [ 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0 ], 'anorm': 0.0 },
	{ 'tc': upper4x4, 'uplo': 'upper', 'N': 4, 'ap': [ 5, 0, 1, 1, 4, 0, 0, 0, 1, 1, 3, 0, 0, 0, 0, 0, 1, 0, 2, 0 ], 'anorm': null },
	{ 'tc': lower4x4, 'uplo': 'lower', 'N': 4, 'ap': [ 5, 0, 1, -1, 0, 0, 0, 0, 4, 0, 1, -1, 0, 0, 3, 0, 1, 0, 2, 0 ], 'anorm': null },
	{ 'tc': nOne, 'uplo': 'upper', 'N': 1, 'ap': [ 3, 0 ], 'anorm': null }
];

function assertArrayClose( got, expected, tol, msg ) {
	let i;
	assert.strictEqual( got.length, expected.length, msg + ' length' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( close( got[ i ], expected[ i ], tol ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + got[ i ] );
	}
}

test( 'zppcon: reference fixture cases', function t() {
	let anorm;
	let rcond;
	let WORK;
	let info;
	let tc;
	let AP;
	let c;
	let N;
	let k;
	for ( k = 0; k < FIXTURE_CASES.length; k++ ) {
		c = FIXTURE_CASES[ k ];
		tc = c.tc;
		N = c.N;
		AP = new Complex128Array( new Float64Array( c.ap ) );
		if ( c.anorm === null ) {
			anorm = zlanhp( 'one-norm', c.uplo, N, AP, 1, 0, new Float64Array( N ), 1, 0 );
			assert.ok( close( anorm, tc.anorm, 1e-14 ), tc.name + ' anorm: expected ' + tc.anorm + ', got ' + anorm );
		} else {
			anorm = c.anorm;
		}
		if ( N > 0 ) {
			info = zpptrf( c.uplo, N, AP, 1, 0 );
			assert.strictEqual( info, 0, tc.name + ' zpptrf info' );
		}
		rcond = new Float64Array( 1 );
		WORK = new Complex128Array( Math.max( 1, 2 * N ) );
		info = zppcon( c.uplo, N, AP, 1, 0, anorm, rcond, WORK, 1, 0, new Float64Array( Math.max( 1, N ) ), 1, 0 );
		assert.strictEqual( info, tc.info, tc.name + ' info' );
		assert.ok( close( rcond[ 0 ], tc.rcond, 1e-12 ), tc.name + ' rcond: expected ' + tc.rcond + ', got ' + rcond[ 0 ] );
		if ( tc.ap_r ) {
			assertArrayClose( reinterpret( AP, 0 ), tc.ap_r, 1e-14, tc.name + ' AP' );
		}
		if ( tc.work_r ) {
			assertArrayClose( reinterpret( WORK, 0 ), tc.work_r, 1e-13, tc.name + ' WORK' );
		}
	}
});
