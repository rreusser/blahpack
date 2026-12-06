/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztrevc3 from './../lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };
import nbmaxCap from './fixtures/nbmax_cap.json' with { type: 'json' };

// FIXTURES //

import right_all_n1 from './fixtures/right_all_n1.json' with { type: 'json' };
import right_all_3x3 from './fixtures/right_all_3x3.json' with { type: 'json' };
import left_all_3x3 from './fixtures/left_all_3x3.json' with { type: 'json' };
import both_all_3x3 from './fixtures/both_all_3x3.json' with { type: 'json' };
import right_all_diag from './fixtures/right_all_diag.json' with { type: 'json' };
import right_all_4x4 from './fixtures/right_all_4x4.json' with { type: 'json' };
import right_backtransform_3x3 from './fixtures/right_backtransform_3x3.json' with { type: 'json' };
import left_backtransform_3x3 from './fixtures/left_backtransform_3x3.json' with { type: 'json' };

function assertClose( actual, expected, tol, msg ) {
	const diff = Math.abs( actual - expected );
	const denom = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	const relErr = diff / denom;
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.strictEqual( actual.length >= expected.length, true, msg + ' length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// HELPERS //

function makeMatrix( vals, N ) {
	const buf = new Complex128Array( N * N );
	const v = reinterpret( buf, 0 );
	let i;
	for ( i = 0; i < vals.length; i++ ) {
		v[ i ] = vals[ i ];
	}
	return buf;
}

// TESTS //

test( 'ztrevc3 is a function', function t() {
	assert.strictEqual( typeof ztrevc3, 'function' );
});

test( 'ztrevc3: N=1 right eigenvectors', function t() {
	const m = new Int32Array( 1 );
	const tc = right_all_n1;
	const T = makeMatrix( [ 5.0, -3.0 ], 1 );
	const VR = new Complex128Array( 1 );
	const VL = new Complex128Array( 1 );
	const WORK = new Complex128Array( 3 );
	const RWORK = new Float64Array( 1 );
	const SELECT = new Uint8Array( 1 );
	const vrv = reinterpret( VR, 0 );

	const info = ztrevc3( 'right', 'all', SELECT, 1, 0, 1, T, 1, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, 1, m, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( vrv, tc.VR, 1e-14, 'VR' );
});

test( 'ztrevc3: right eigenvectors, all, 3x3', function t() {
	const m = new Int32Array( 1 );
	const tc = right_all_3x3;
	const N = 3;
	const T = makeMatrix( [
		1.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		0.5, 0.0,  2.0, -1.0, 0.0, 0.0,
		0.0, 0.3,  0.2, 0.1,  3.0, 0.0
	], N );
	const VR = new Complex128Array( N * N );
	const VL = new Complex128Array( N * N );
	const WORK = new Complex128Array( 3 * N );
	const RWORK = new Float64Array( N );
	const SELECT = new Uint8Array( N );
	const vrv = reinterpret( VR, 0 );

	const info = ztrevc3( 'right', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( vrv, tc.VR, 1e-13, 'VR' );
});

test( 'ztrevc3: left eigenvectors, all, 3x3', function t() {
	const m = new Int32Array( 1 );
	const tc = left_all_3x3;
	const N = 3;
	const T = makeMatrix( [
		1.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		0.5, 0.0,  2.0, -1.0, 0.0, 0.0,
		0.0, 0.3,  0.2, 0.1,  3.0, 0.0
	], N );
	const VR = new Complex128Array( N * N );
	const VL = new Complex128Array( N * N );
	const WORK = new Complex128Array( 3 * N );
	const RWORK = new Float64Array( N );
	const SELECT = new Uint8Array( N );
	const vlv = reinterpret( VL, 0 );

	const info = ztrevc3( 'left', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( vlv, tc.VL, 1e-13, 'VL' );
});

test( 'ztrevc3: both eigenvectors, all, 3x3', function t() {
	const m = new Int32Array( 1 );
	const tc = both_all_3x3;
	const N = 3;
	const T = makeMatrix( [
		1.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		0.5, 0.0,  2.0, -1.0, 0.0, 0.0,
		0.0, 0.3,  0.2, 0.1,  3.0, 0.0
	], N );
	const VR = new Complex128Array( N * N );
	const VL = new Complex128Array( N * N );
	const WORK = new Complex128Array( 3 * N );
	const RWORK = new Float64Array( N );
	const SELECT = new Uint8Array( N );
	const vrv = reinterpret( VR, 0 );
	const vlv = reinterpret( VL, 0 );

	const info = ztrevc3( 'both', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( vrv, tc.VR, 1e-13, 'VR' );
	assertArrayClose( vlv, tc.VL, 1e-13, 'VL' );
});

test( 'ztrevc3: right eigenvectors, diagonal matrix', function t() {
	const m = new Int32Array( 1 );
	const tc = right_all_diag;
	const N = 3;
	const T = makeMatrix( [
		2.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		0.0, 0.0,  3.0, -2.0, 0.0, 0.0,
		0.0, 0.0,  0.0, 0.0,  1.0, 0.0
	], N );
	const VR = new Complex128Array( N * N );
	const VL = new Complex128Array( N * N );
	const WORK = new Complex128Array( 3 * N );
	const RWORK = new Float64Array( N );
	const SELECT = new Uint8Array( N );
	const vrv = reinterpret( VR, 0 );

	const info = ztrevc3( 'right', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.INFO );
	// For diagonal matrix, eigenvectors should be identity columns
	// VR is NxN col-major complex: VR(i,j) = vrv[(j*N+i)*2], vrv[(j*N+i)*2+1]
	assertClose( vrv[ 0 ], 1.0, 1e-14, 'VR(0,0) re' );
	assertClose( vrv[ 1 ], 0.0, 1e-14, 'VR(0,0) im' );
	assertClose( vrv[ 8 ], 1.0, 1e-14, 'VR(1,1) re' );
	assertClose( vrv[ 9 ], 0.0, 1e-14, 'VR(1,1) im' );
});

test( 'ztrevc3: right eigenvectors, 4x4', function t() {
	const m = new Int32Array( 1 );
	const tc = right_all_4x4;
	const N = 4;
	const T = makeMatrix( [
		1.0, 0.0,   0.0, 0.0,   0.0, 0.0,   0.0, 0.0,
		0.5, 0.2,   2.0, 1.0,   0.0, 0.0,   0.0, 0.0,
		0.1, 0.0,   0.3, -0.1,  3.0, -1.0,  0.0, 0.0,
		0.0, 0.3,   0.0, 0.0,   0.4, 0.2,   4.0, 0.0
	], N );
	const VR = new Complex128Array( N * N );
	const VL = new Complex128Array( N * N );
	const WORK = new Complex128Array( 3 * N );
	const RWORK = new Float64Array( N );
	const SELECT = new Uint8Array( N );
	const vrv = reinterpret( VR, 0 );

	const info = ztrevc3( 'right', 'all', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( vrv, tc.VR, 1e-12, 'VR' );
});

test( 'ztrevc3: right backtransform with identity, 3x3', function t() {
	const m = new Int32Array( 1 );
	const tc = right_backtransform_3x3;
	const N = 3;
	const T = makeMatrix( [
		1.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		0.5, 0.0,  2.0, -1.0, 0.0, 0.0,
		0.0, 0.3,  0.2, 0.1,  3.0, 0.0
	], N );
	// VR = identity
	const VR = makeMatrix( [
		1.0, 0.0,  0.0, 0.0,  0.0, 0.0,
		0.0, 0.0,  1.0, 0.0,  0.0, 0.0,
		0.0, 0.0,  0.0, 0.0,  1.0, 0.0
	], N );
	const VL = new Complex128Array( N * N );
	const WORK = new Complex128Array( 3 * N );
	const RWORK = new Float64Array( N );
	const SELECT = new Uint8Array( N );
	const vrv = reinterpret( VR, 0 );

	const info = ztrevc3( 'right', 'backtransform', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( vrv, tc.VR, 1e-13, 'VR' );
});

test( 'ztrevc3: left backtransform with identity, 3x3', function t() {
	const m = new Int32Array( 1 );
	const tc = left_backtransform_3x3;
	const N = 3;
	const T = makeMatrix( [
		1.0, 1.0,  0.0, 0.0,  0.0, 0.0,
		0.5, 0.0,  2.0, -1.0, 0.0, 0.0,
		0.0, 0.3,  0.2, 0.1,  3.0, 0.0
	], N );
	// VL = identity
	const VL = makeMatrix( [
		1.0, 0.0,  0.0, 0.0,  0.0, 0.0,
		0.0, 0.0,  1.0, 0.0,  0.0, 0.0,
		0.0, 0.0,  0.0, 0.0,  1.0, 0.0
	], N );
	const VR = new Complex128Array( N * N );
	const WORK = new Complex128Array( 3 * N );
	const RWORK = new Float64Array( N );
	const SELECT = new Uint8Array( N );
	const vlv = reinterpret( VL, 0 );

	const info = ztrevc3( 'left', 'backtransform', SELECT, 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( m[ 0 ], tc.M, 'M' );
	assert.strictEqual( info, tc.INFO );
	assertArrayClose( vlv, tc.VL, 1e-13, 'VL' );
});

test( 'ztrevc3: N=0 returns immediately', function t() {
	const m = new Int32Array( 1 );
	const T = new Complex128Array( 1 );
	const VR = new Complex128Array( 1 );
	const VL = new Complex128Array( 1 );
	const WORK = new Complex128Array( 3 );
	const RWORK = new Float64Array( 1 );
	const SELECT = new Uint8Array( 1 );

	const info = ztrevc3( 'right', 'all', SELECT, 1, 0, 0, T, 1, 1, 0, VL, 1, 1, 0, VR, 1, 1, 0, 0, m, WORK, 1, 0, RWORK, 1, 0 );
	assert.strictEqual( info, 0 );
});

/**
* Returns a deterministic generator of values in [-1,1).
*
* @private
* @param {integer} seed - seed
* @returns {Function} generator
*/
function lcg( seed ) {
	let s = seed;
	return function rand() {
		s = ( ( s * 1103515245 ) + 12345 ) % 2147483648;
		return ( s / 1073741824 ) - 1.0;
	};
}

/**
* Back-transforms the eigenvectors of a deterministic upper triangular matrix with a NaN-poisoned WORK of `lwork` elements.
*
* @private
* @param {string} side - side
* @param {string} howmny - howmny
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} lwork - workspace length
* @returns {Object} `VL`, `VR` and `WORK` (interleaved views)
*/
function run( side, howmny, N, lwork ) {
	const rand = lcg( 7 );
	const T = new Complex128Array( N * N );
	const tv = reinterpret( T, 0 );
	const VL = new Complex128Array( N * N );
	const VR = new Complex128Array( N * N );
	const vl = reinterpret( VL, 0 );
	const vr = reinterpret( VR, 0 );
	const WORK = new Complex128Array( lwork );
	const wv = reinterpret( WORK, 0 );
	const m = new Int32Array( 1 );
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= j; i++ ) {
			tv[ 2 * ( i + ( j * N ) ) ] = ( ( i === j ) ? 3.0 : 1.0 ) * rand();
			tv[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = rand();
		}
	}
	for ( i = 0; i < 2 * N * N; i++ ) {
		vl[ i ] = rand();
		vr[ i ] = vl[ i ];
	}
	wv.fill( NaN );
	const t0 = new Float64Array( tv );
	const info = ztrevc3( side, howmny, new Uint8Array( N ), 1, 0, N, T, 1, N, 0, VL, 1, N, 0, VR, 1, N, 0, N, m, WORK, 1, 0, new Float64Array( N ), 1, 0 );
	assert.equal( info, 0, 'info' );
	assert.equal( m[ 0 ], N, 'M' );
	assert.deepStrictEqual( Array.from( tv ), Array.from( t0 ), 'T is restored' );
	return {
		'VL': vl,
		'VR': vr,
		'WORK': wv
	};
}

test( 'ztrevc3: at N=70 the blocked back-transformation (NB = 8, 20, 64, 128) matches the minimum WORK (2*N, NB = 1)', function t() {
	const N = 70;
	[ 'right', 'left', 'both' ].forEach( function eachSide( side ) {
		const expected = run( side, 'backtransform', N, 2 * N );
		[ N + ( 2 * N * 8 ), N + ( 2 * N * 20 ), N + ( 2 * N * 64 ), N + ( 2 * N * 200 ) ].forEach( function eachLwork( lwork ) {
			const out = run( side, 'backtransform', N, lwork );
			[ 'VL', 'VR' ].forEach( function eachMatrix( name ) {
				let vmax = 0.0;
				let i;
				for ( i = 0; i < 2 * N * N; i++ ) {
					vmax = Math.max( vmax, Math.abs( expected[ name ][ i ] ) );
				}
				for ( i = 0; i < 2 * N * N; i++ ) {
					assert.ok( Math.abs( out[ name ][ i ] - expected[ name ][ i ] ) <= 1e-13 * vmax, side + ' LWORK=' + lwork + ' ' + name + '[' + i + ']: expected ' + expected[ name ][ i ] + ', got ' + out[ name ][ i ] );
				}
			});
		});
	});
});

test( 'ztrevc3: the back-transformation is blocked exactly when WORK has at least N + 2*N*8 elements, as in the reference', function t() {
	const N = 12;
	const lwork = N + ( 2 * N * 8 );
	let out;
	let i;

	// Blocked: the reference zeroes WORK's N-by-(1+2*NB) matrix and uses it all.
	out = run( 'both', 'backtransform', N, lwork );
	for ( i = 0; i < 2 * lwork; i++ ) {
		assert.ok( !isNaN( out.WORK[ i ] ), 'blocked: WORK[' + i + '] is used' );
	}

	// One element short: NB = 1, which uses only the first 2*N elements.
	out = run( 'both', 'backtransform', N, lwork - 1 );
	for ( i = 4 * N; i < 2 * ( lwork - 1 ); i++ ) {
		assert.ok( isNaN( out.WORK[ i ] ), 'NB = 1: WORK[' + i + '] is untouched' );
	}

	// Without back-transformation, no blocking whatever the length.
	out = run( 'both', 'all', N, lwork );
	for ( i = 4 * N; i < 2 * lwork; i++ ) {
		assert.ok( isNaN( out.WORK[ i ] ), 'all: WORK[' + i + '] is untouched' );
	}
});

test( 'ztrevc3: WORK one element below the minimum (2*N) throws; N = 0 needs no WORK', function t() {
	const N = 4;
	const m = new Int32Array( 1 );
	assert.throws( function throws() {
		ztrevc3( 'right', 'all', new Uint8Array( N ), 1, 0, N, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N * N ), 1, N, 0, N, m, new Complex128Array( ( 2 * N ) + 1 ), 1, 2, new Float64Array( N ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		ztrevc3( 'right', 'all', new Uint8Array( N ), 1, 0, N, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( N * N ), 1, N, 0, N, m, null, 1, 0, new Float64Array( N ), 1, 0 );
	}, RangeError );
	assert.equal( ztrevc3( 'right', 'all', new Uint8Array( 1 ), 1, 0, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0, 0, m, new Complex128Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0 ), 0, 'N = 0' );
	assert.equal( m[ 0 ], 0, 'M = 0' );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every SIDE x HOWMNY, upper triangular T
// from seven families (well conditioned; equal or nearly equal eigenvalues,
// which the SMIN floor perturbs; off-diagonals up to 1e300; every entry below
// SMLNUM; log-uniform magnitudes; large off-diagonals; nearly equal eigenvalues
// with large off-diagonals), entries with a random phase, the input Q (HOWMNY =
// 'B') or SELECT (HOWMNY = 'S'), LWORK, and the reference outputs VR, VL and M
// (`test/fortran/test_ztrevc3.f90`). HOWMNY = 'B' runs with LWORK = 2*N (one
// vector at a time, zgemv) and LWORK = N + 2*N*8 (blocked, zgemm); the large
// cases (N = 17 with NB = 8, N = 10 with NB = 9) flush several blocks, and
// their T and Q come from an exact formula rebuilt here (`formulaCase`). The
// JS routine takes LWORK from WORK's length, so WORK holds LWORK elements past
// its offset plus one sentinel, which leaves NB unchanged. Each case runs twice: column-major with
// LDT = LDV = N, the entries of T below the diagonal, WORK, RWORK and (HOWMNY =
// 'A' or 'S') VL and VR poisoned with NaN, one more poisoned column past VL and
// VR, and a distinct sentinel around every array; the outputs must match the
// reference bit for bit, T must come back unchanged, and every slot outside the
// outputs must keep its poison. Then row-major T with LDT > N, VL and VR with a
// row stride of 2 and a padded column stride, a strided SELECT and nonzero
// offsets, which must agree with the first run bit for bit.

const SENT_T = 4.9896007738368e+291; // 2^969
const SENT_V = 2.4948003869184e+291; // 2^968
const SENT_W = 1.2474001934592e+291; // 2^967
const SENT_R = 6.237000967296e+290; // 2^966
const SEL_POISON = 7;

/**
* Returns a battery case's number, or a NaN, from its fixture value.
*
* @private
* @param {*} v - fixture value
* @returns {number} number
*/
function num( v ) {
	return ( v === 'NaN' ) ? NaN : v;
}

/**
* Returns a battery case with T and Q filled in from the exact formula of the large blocked cases (`formula` in `test/fortran/test_ztrevc3.f90`).
*
* @private
* @param {Object} tc - test case
* @returns {Object} test case
*/
function formulaCase( tc ) {
	const N = tc.N;
	const out = Object.assign( {}, tc );
	let i;
	let j;
	if ( tc.T ) {
		return tc;
	}
	out.T = [];
	out.Q = [];
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= N; i++ ) {
			if ( i < j ) {
				out.T.push( ( ( ( ( 3 * i ) + ( 5 * j ) ) % 11 ) - 5 ) / 8.0, ( ( ( ( 7 * i ) + ( 2 * j ) ) % 9 ) - 4 ) / 8.0 );
			} else if ( i === j ) {
				out.T.push( j, ( ( 3 * j ) % 5 ) - 2 );
			} else {
				out.T.push( 0.0, 0.0 );
			}
			out.Q.push( ( ( ( ( 5 * i ) + ( 3 * j ) ) % 13 ) - 6 ) / 16.0, ( ( ( ( 2 * i ) + ( 7 * j ) ) % 11 ) - 5 ) / 16.0 );
		}
	}
	return out;
}

/**
* Runs one battery case in a given layout and checks its storage.
*
* @private
* @param {Object} tc - test case
* @param {Object} lay - layout in complex elements (`sT1`, `sT2`, `oT`, `sV1`, `sV2`, `oV`, `sS`, `oS`, `oW`, `oR`, `pad`)
* @param {string} msg - message
* @returns {Object} outputs (`info`, `M`, `VR`, `VL`)
*/
function checkRun( tc, lay, msg ) {
	const N = tc.N;
	const over = ( tc.howmny === 'B' );
	const ncol = ( over ) ? N : tc.M;
	const T = new Complex128Array( lay.oT + ( lay.sT1 * N ) + ( lay.sT2 * N ) + lay.pad );
	const VL = new Complex128Array( lay.oV + ( lay.sV1 * N ) + ( lay.sV2 * ( N + 1 ) ) + lay.pad );
	const VR = new Complex128Array( lay.oV + ( lay.sV1 * N ) + ( lay.sV2 * ( N + 1 ) ) + lay.pad );
	const SELECT = new Uint8Array( lay.oS + ( lay.sS * N ) + lay.pad );
	const WORK = new Complex128Array( lay.oW + tc.lwork + 1 );
	const RWORK = new Float64Array( lay.oR + N + lay.pad );
	const M = new Int32Array([ -1 ]);
	const tv = reinterpret( T, 0 );
	const vl = reinterpret( VL, 0 );
	const vr = reinterpret( VR, 0 );
	const wv = reinterpret( WORK, 0 );
	const tin = {};
	const vin = {};
	const out = {};
	let info;
	let idx;
	let i;
	let j;
	tv.fill( SENT_T );
	vl.fill( SENT_V );
	vr.fill( SENT_V );
	wv.fill( SENT_W );
	RWORK.fill( SENT_R );
	SELECT.fill( SEL_POISON );
	wv.fill( NaN, 2 * lay.oW, 2 * ( lay.oW + tc.lwork ) );
	RWORK.fill( NaN, lay.oR, lay.oR + N );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oT + ( i * lay.sT1 ) + ( j * lay.sT2 ) );
			tv[ idx ] = ( i <= j ) ? num( tc.T[ 2 * ( i + ( j * N ) ) ] ) : NaN;
			tv[ idx + 1 ] = ( i <= j ) ? num( tc.T[ ( 2 * ( i + ( j * N ) ) ) + 1 ] ) : NaN;
			tin[ idx ] = true;
		}
		SELECT[ lay.oS + ( j * lay.sS ) ] = ( tc.howmny === 'S' ) ? tc.select[ j ] : SEL_POISON;
	}
	for ( j = 0; j <= N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oV + ( i * lay.sV1 ) + ( j * lay.sV2 ) );
			vin[ idx ] = j;
			vl[ idx ] = ( over && j < N && tc.side !== 'R' ) ? tc.Q[ 2 * ( i + ( j * N ) ) ] : NaN;
			vl[ idx + 1 ] = ( over && j < N && tc.side !== 'R' ) ? tc.Q[ ( 2 * ( i + ( j * N ) ) ) + 1 ] : NaN;
			vr[ idx ] = ( over && j < N && tc.side !== 'L' ) ? tc.Q[ 2 * ( i + ( j * N ) ) ] : NaN;
			vr[ idx + 1 ] = ( over && j < N && tc.side !== 'L' ) ? tc.Q[ ( 2 * ( i + ( j * N ) ) ) + 1 ] : NaN;
		}
	}
	info = ztrevc3( { 'R': 'right', 'L': 'left', 'B': 'both' }[ tc.side ], { 'A': 'all', 'B': 'backtransform', 'S': 'selected' }[ tc.howmny ], SELECT, lay.sS, lay.oS, N, T, lay.sT1, lay.sT2, lay.oT, VL, lay.sV1, lay.sV2, lay.oV, VR, lay.sV1, lay.sV2, lay.oV, N, M, WORK, 1, lay.oW, RWORK, 1, lay.oR ); // eslint-disable-line max-len
	out.info = info;
	out.M = M[ 0 ];

	// T comes back unchanged, and nothing outside it is written:
	for ( idx = 0; idx < tv.length; idx += 2 ) {
		if ( tin[ idx ] === void 0 ) {
			assert.ok( tv[ idx ] === SENT_T && tv[ idx + 1 ] === SENT_T, msg + ': T slot ' + ( idx / 2 ) + ' outside the matrix was written' );
		}
	}
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			idx = 2 * ( lay.oT + ( i * lay.sT1 ) + ( j * lay.sT2 ) );
			assert.ok( Object.is( tv[ idx ], ( i <= j ) ? num( tc.T[ 2 * ( i + ( j * N ) ) ] ) : NaN ) && Object.is( tv[ idx + 1 ], ( i <= j ) ? num( tc.T[ ( 2 * ( i + ( j * N ) ) ) + 1 ] ) : NaN ), msg + ': T(' + i + ',' + j + ') changed' );
		}
	}

	// VL and VR: the first ncol columns (of a side asked for) are the output, the rest keeps its poison:
	out.VR = gather( vr, ( tc.side === 'L' ) ? 0 : ncol, 'VR' );
	out.VL = gather( vl, ( tc.side === 'R' ) ? 0 : ncol, 'VL' );
	out.SELECT = [];
	for ( i = 0; i < SELECT.length; i++ ) {
		if ( i >= lay.oS && ( i - lay.oS ) % lay.sS === 0 && ( i - lay.oS ) / lay.sS < N ) {
			out.SELECT.push( SELECT[ i ] );
		} else {
			assert.equal( SELECT[ i ], SEL_POISON, msg + ': slot ' + i + ' outside SELECT was written' );
		}
	}
	for ( i = 0; i < wv.length; i++ ) {
		if ( i < 2 * lay.oW || i >= 2 * ( lay.oW + tc.lwork ) ) {
			assert.ok( wv[ i ] === SENT_W, msg + ': slot ' + i + ' outside WORK was written' );
		}
	}
	for ( i = 0; i < RWORK.length; i++ ) {
		if ( i < lay.oR || i >= lay.oR + N ) {
			assert.ok( RWORK[ i ] === SENT_R, msg + ': slot ' + i + ' outside RWORK was written' );
		}
	}
	return out;

	/**
	* Returns the first `nc` columns of a vector matrix (interleaved), asserting that every other slot keeps its poison.
	*
	* @private
	* @param {Float64Array} v - view
	* @param {NonNegativeInteger} nc - columns written
	* @param {string} name - name
	* @returns {Array} entries
	*/
	function gather( v, nc, name ) {
		const res = [];
		let k;
		for ( k = 0; k < v.length; k += 2 ) {
			if ( vin[ k ] === void 0 ) {
				assert.ok( v[ k ] === SENT_V && v[ k + 1 ] === SENT_V, msg + ': ' + name + ' slot ' + ( k / 2 ) + ' outside the matrix was written' );
			} else if ( vin[ k ] >= nc ) {
				assert.ok( Number.isNaN( v[ k ] ) && Number.isNaN( v[ k + 1 ] ), msg + ': ' + name + ' column ' + vin[ k ] + ' past the output was written' );
			}
		}
		for ( k = 0; k < nc; k++ ) {
			for ( i = 0; i < N; i++ ) {
				idx = 2 * ( lay.oV + ( i * lay.sV1 ) + ( k * lay.sV2 ) );
				res.push( v[ idx ], v[ idx + 1 ] );
			}
		}
		return res;
	}
}

test( 'ztrevc3.strided: reference battery (VR, VL, M; poisoned storage; sentinels; layout invariance)', function t() {
	const unit = {
		'sT1': 1,
		'sT2': 0,
		'oT': 0,
		'sV1': 1,
		'sV2': 0,
		'oV': 0,
		'sS': 1,
		'oS': 0,
		'oW': 0,
		'oR': 0,
		'pad': 3
	};
	const strided = {
		'sT1': 0,
		'sT2': 1,
		'oT': 3,
		'sV1': 2,
		'sV2': 0,
		'oV': 5,
		'sS': 2,
		'oS': 1,
		'oW': 4,
		'oR': 2,
		'pad': 2
	};
	let other;
	let base;
	let tc;
	let k;
	for ( k = 0; k < battery.length; k++ ) {
		tc = formulaCase( battery[ k ] );
		unit.sT2 = tc.N;
		unit.sV2 = tc.N;
		strided.sT1 = tc.N + 2;
		strided.sV2 = ( 2 * tc.N ) + 3;
		base = checkRun( tc, unit, tc.name );
		assert.equal( base.info, tc.info, tc.name + ': info' );
		assert.equal( base.M, tc.M, tc.name + ': M' );
		if ( tc.side !== 'L' ) {
			assert.deepStrictEqual( base.VR, tc.VR.map( num ), tc.name + ': VR' );
		}
		if ( tc.side !== 'R' ) {
			assert.deepStrictEqual( base.VL, tc.VL.map( num ), tc.name + ': VL' );
		}
		other = checkRun( tc, strided, tc.name + ': strided' );
		assert.deepStrictEqual( other, base, tc.name + ': strided layout agrees' );
	}
});

test( 'ztrevc3.strided: NB is capped at NBMAX = 128 (N = 130, WORK with room for NB = 129; reference VR(:, 0:3) bit for bit)', function t() {
	// T and Q are the formula of the large battery cases at N = 130, with Q( 0, 5 ) = NaN. With NB = 128 the right vectors ki = 129..2 form one block, whose zgemm spans every column of Q, and ki = 1, 0 the next, which spans two; with NB = 129 ki = 1 would join the first block and pick up the NaN (0 * NaN). `test/fortran/test_ztrevc3.f90` (`run_nbmax`) prints VR( :, 0:3 ).
	const tc = formulaCase( nbmaxCap );
	const N = tc.N;
	const T = new Complex128Array( tc.T );
	const VR = new Complex128Array( tc.Q );
	const WORK = new Complex128Array( tc.lwork );
	const RWORK = new Float64Array( N );
	const M = new Int32Array( 1 );
	const vr = reinterpret( VR, 0 );
	let info;
	let i;
	vr[ 2 * 5 * N ] = NaN;
	info = ztrevc3( 'right', 'backtransform', new Uint8Array( N ), 1, 0, N, T, 1, N, 0, new Complex128Array( 1 ), 1, 1, 0, VR, 1, N, 0, N, M, WORK, 1, 0, RWORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.equal( M[ 0 ], tc.M, 'M' );
	for ( i = 0; i < 2 * N * 4; i++ ) {
		assert.ok( Object.is( vr[ i ], num( tc.VR[ i ] ) ), 'VR[' + i + ']: expected ' + tc.VR[ i ] + ', got ' + vr[ i ] );
	}
});
