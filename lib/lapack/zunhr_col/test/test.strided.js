/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zunhr_col from './../lib/strided.js';


// FIXTURES //

import fx5x3Nb2 from './fixtures/5x3_nb2.json' with { type: 'json' };
import fx6x3Nb5 from './fixtures/6x3_nb5.json' with { type: 'json' };
import fx2x2Negcone from './fixtures/2x2_negcone.json' with { type: 'json' };


// FUNCTIONS //

function approxEqual( actual, expected, tol, msg ) {
	const abs = Math.abs( actual - expected );
	const ref = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( abs <= tol * ref, msg + ' got=' + actual + ' expected=' + expected );
}

// Build an MxN identity-like matrix in Complex128Array (column-major).
function identityM( M, N ) {
	const A = new Complex128Array( M * N );
	const v = reinterpret( A, 0 );
	let k;
	for ( k = 0; k < Math.min( M, N ); k += 1 ) {
		v[ 2 * ( k + ( k * M ) ) ] = 1.0;
	}
	return A;
}

// Build an MxN matrix with -1 on the diagonal.
function negIdentityM( M, N ) {
	const A = new Complex128Array( M * N );
	const v = reinterpret( A, 0 );
	let k;
	for ( k = 0; k < Math.min( M, N ); k += 1 ) {
		v[ 2 * ( k + ( k * M ) ) ] = -1.0;
	}
	return A;
}


/**
* Runs a fixture case: a unitary Q from ZGEQRF + ZUNGQR, compared to the reference.
*
* @private
* @param {Object} tc - fixture case
* @param {number} M - rows
* @param {number} N - columns
* @param {number} nb - block size
* @param {number} [fill=0] - initial value of every real and imaginary part of `T`
*/
function runCase( tc, M, N, nb, fill ) {
	const ldt = Math.min( nb, N );
	const A = new Complex128Array( tc.q_in );
	const T = new Complex128Array( ldt * N );
	reinterpret( T, 0 ).fill( fill || 0.0 );
	const d = new Complex128Array( N );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, ldt, 0, d, 1, 0 );
	const Av = reinterpret( A, 0 );
	const Tv = reinterpret( T, 0 );
	const dv = reinterpret( d, 0 );
	let i;
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( Tv.length, tc.t.length, 't length' );
	for ( i = 0; i < tc.a.length; i += 1 ) {
		approxEqual( Av[ i ], tc.a[ i ], 1e-12, 'a[' + i + ']' );
	}
	for ( i = 0; i < tc.t.length; i += 1 ) {
		approxEqual( Tv[ i ], tc.t[ i ], 1e-12, 't[' + i + ']' );
	}
	for ( i = 0; i < tc.d.length; i += 1 ) {
		approxEqual( dv[ i ], tc.d[ i ], 1e-14, 'd[' + i + ']' );
	}
}


// TESTS //

test( 'zunhr_col: 5x3 with NB=2 (fixture)', function t() {
	runCase( fx5x3Nb2, 5, 3, 2 );
});

test( 'zunhr_col: 6x3 with NB=5 (NB > N; LAPACK 3.12.1 bounds the zeroing by min(NB,N))', function t() {
	runCase( fx6x3Nb5, 6, 3, 5 );
});

test( 'zunhr_col: T starting as garbage gives the same T (the strict lower part is zeroed through row MIN(NB,N))', function t() {
	// A single full panel writes every entry of T, so its initial contents
	// Must not matter:
	runCase( fx6x3Nb5, 6, 3, 5, 99.0 );
});

test( 'zunhr_col: main export is a function', function t() {
	assert.strictEqual( typeof zunhr_col, 'function', 'is a function' );
});

test( 'zunhr_col: N > M is rejected (reference INFO = -2)', function t() {
	assert.throws( function throws() {
		zunhr_col( 0, 3, 1, new Complex128Array( 0 ), 1, 1, 0, new Complex128Array( 3 ), 1, 1, 0, new Complex128Array( 3 ), 1, 0 );
	}, RangeError );
});

test( 'zunhr_col: N=0 quick return', function t() {
	const info = zunhr_col( 3, 0, 1, new Complex128Array( 0 ), 1, 3, 0, new Complex128Array( 0 ), 1, 1, 0, new Complex128Array( 0 ), 1, 0 );
	assert.strictEqual( info, 0 );
});

test( 'zunhr_col: 3x3 identity, nb=1 (D = all -1)', function t() {
	const M = 3;
	const N = 3;
	const nb = 1;
	const A = identityM( M, N );
	const T = new Complex128Array( nb * N );
	const d = new Complex128Array( N );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, nb, 0, d, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	approxEqual( d.get( 0 ).re, -1.0, 1e-12, 'd[0]' );
	approxEqual( d.get( 1 ).re, -1.0, 1e-12, 'd[1]' );
	approxEqual( d.get( 2 ).re, -1.0, 1e-12, 'd[2]' );
});

test( 'zunhr_col: 3x3 negative identity, nb=1 (D = all +1, exercises zscal branch)', function t() {
	const M = 3;
	const N = 3;
	const nb = 1;
	const A = negIdentityM( M, N );
	const T = new Complex128Array( nb * N );
	const d = new Complex128Array( N );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, nb, 0, d, 1, 0 );
	assert.strictEqual( info, 0, 'info' );

	// For input -I, signs are +1, and the D[j]==1 branch (zscal CNEG_ONE) runs.
	approxEqual( d.get( 0 ).re, 1.0, 1e-12, 'd[0]' );
	approxEqual( d.get( 1 ).re, 1.0, 1e-12, 'd[1]' );
	approxEqual( d.get( 2 ).re, 1.0, 1e-12, 'd[2]' );
});

test( 'zunhr_col: 4x2 (M>N) identity, nb=1 — exercises ztrsm branch', function t() {
	const M = 4;
	const N = 2;
	const nb = 1;
	const A = identityM( M, N );
	const T = new Complex128Array( nb * N );
	const d = new Complex128Array( N );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, nb, 0, d, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	approxEqual( d.get( 0 ).re, -1.0, 1e-12, 'd[0]' );
	approxEqual( d.get( 1 ).re, -1.0, 1e-12, 'd[1]' );
});

test( 'zunhr_col: 4x4 identity nb=2 — exercises panel zero-out loop', function t() {
	const M = 4;
	const N = 4;
	const nb = 2;
	const A = identityM( M, N );
	const T = new Complex128Array( nb * N );
	const d = new Complex128Array( N );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, nb, 0, d, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	approxEqual( d.get( 0 ).re, -1.0, 1e-12, 'd[0]' );
	approxEqual( d.get( 3 ).re, -1.0, 1e-12, 'd[3]' );
});

test( 'zunhr_col: 5x5 identity nb=3 — multi-panel blocked path', function t() {
	const M = 5;
	const N = 5;
	const nb = 3;
	const A = identityM( M, N );
	const T = new Complex128Array( nb * N );
	const d = new Complex128Array( N );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, nb, 0, d, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	approxEqual( d.get( 4 ).re, -1.0, 1e-12, 'd[4]' );
});

test( 'zunhr_col: mixed signs (alternating ±1 diagonal)', function t() {
	const M = 4;
	const N = 4;
	const nb = 2;
	const A = new Complex128Array( M * N );
	const v = reinterpret( A, 0 );
	v[ 2 * 0 ] = 1.0;
	v[ 2 * 5 ] = -1.0;
	v[ 2 * 10 ] = 1.0;
	v[ 2 * 15 ] = -1.0;
	const T = new Complex128Array( nb * N );
	const d = new Complex128Array( N );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, nb, 0, d, 1, 0 );
	assert.strictEqual( info, 0, 'info' );

	// Expect d to negate input diagonal sign.
	approxEqual( d.get( 0 ).re, -1.0, 1e-12, 'd[0]' );
	approxEqual( d.get( 1 ).re, 1.0, 1e-12, 'd[1]' );
	approxEqual( d.get( 2 ).re, -1.0, 1e-12, 'd[2]' );
	approxEqual( d.get( 3 ).re, 1.0, 1e-12, 'd[3]' );
});

test( 'zunhr_col: 6x6 identity nb=2 (multiple complete panels)', function t() {
	const M = 6;
	const N = 6;
	const nb = 2;
	const A = identityM( M, N );
	const T = new Complex128Array( nb * N );
	const d = new Complex128Array( N );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, nb, 0, d, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	let i;
	for ( i = 0; i < N; i += 1 ) {
		approxEqual( d.get( i ).re, -1.0, 1e-12, 'd[' + i + ']' );
	}
});

test( 'zunhr_col: 5x3 (M>N) identity nb=2', function t() {
	const M = 5;
	const N = 3;
	const nb = 2;
	const A = identityM( M, N );
	const T = new Complex128Array( nb * N );
	const d = new Complex128Array( N );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, nb, 0, d, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	approxEqual( d.get( 0 ).re, -1.0, 1e-12, 'd[0]' );
	approxEqual( d.get( 1 ).re, -1.0, 1e-12, 'd[1]' );
	approxEqual( d.get( 2 ).re, -1.0, 1e-12, 'd[2]' );
});

test( 'zunhr_col: 1x1 identity nb=1', function t() {
	const M = 1;
	const N = 1;
	const nb = 1;
	const A = identityM( M, N );
	const T = new Complex128Array( 1 );
	const d = new Complex128Array( 1 );
	const info = zunhr_col( M, N, nb, A, 1, M, 0, T, 1, nb, 0, d, 1, 0 );
	assert.strictEqual( info, 0, 'info' );
	approxEqual( d.get( 0 ).re, -1.0, 1e-10, 'd[0]' );
});


// COMPLEX MINUS ONE (ticket 0147) //

test( 'zunhr_col: ZSCAL by the reference\'s -CONE = (-1, -0) keeps the sign of a zero real part (bit for bit)', function t() {
	// Q = [[c, i s], [i s, c]] with c = -0.6, s = -0.8: D(2) = +1, so the
	// Purely imaginary U(1,2) = (0, -0.8) is scaled by -CONE. Its real part is
	// -0 with (-1, -0) and +0 with (-1, +0); the reference gives -0.
	const tc = fx2x2Negcone;
	const A = new Complex128Array( tc.q_in );
	const T = new Complex128Array( 4 );
	const d = new Complex128Array( 2 );
	const info = zunhr_col( 2, 2, 2, A, 1, 2, 0, T, 1, 2, 0, d, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( T, 0 ) ), tc.t, 't' );
	assert.deepStrictEqual( Array.from( reinterpret( A, 0 ) ), tc.a, 'a' );
	assert.deepStrictEqual( Array.from( reinterpret( d, 0 ) ), tc.d, 'd' );
});
