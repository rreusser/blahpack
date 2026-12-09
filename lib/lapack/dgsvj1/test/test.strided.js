/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import stridedFn from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dgsvj1.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


// VARIABLES //

const EPS = 2.220446049250313e-16;
const SFMIN = 2.2250738585072014e-308;
const TOL = 1.0e-10;


// FUNCTIONS //

/**
* Finds a fixture case by name.
*
* @private
* @param {string} name - case name
* @returns {Object} fixture case
*/
function findCase( name ) {
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Asserts relative closeness.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertClose( actual, expected, tol, msg ) {
	const denom = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	const err = Math.abs( actual - expected ) / denom;
	assert.ok( err <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (err=' + err + ')' );
}

/**
* Asserts element-wise array closeness.
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array} expected - expected values
* @param {number} tol - tolerance
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Computes initial column norms of an `M x N` column-major matrix.
*
* @private
* @param {Float64Array} a - input matrix
* @param {integer} M - number of rows
* @param {integer} N - number of columns
* @returns {Float64Array} column norms
*/
function initialSva( a, M, N ) {
	let s, j, i;
	const out = new Float64Array( N );
	for ( j = 0; j < N; j++ ) {
		s = 0;
		for ( i = 0; i < M; i++ ) {
			s += a[ ( j * M ) + i ] * a[ ( j * M ) + i ];
		}
		out[ j ] = Math.sqrt( s );
	}
	return out;
}


// TESTS //

test( 'strided is a function', function t() {
	assert.strictEqual( typeof stridedFn, 'function', 'is a function' );
});

test( 'strided: throws TypeError for invalid jobv', function t() {
	assert.throws( function throws() {
		stridedFn( 'invalid', 2, 2, 1, new Float64Array( 4 ), 1, 2, 0, new Float64Array( 2 ), 1, 0, new Float64Array( 2 ), 1, 0, 0, new Float64Array( 1 ), 1, 1, 0, EPS, SFMIN, TOL, 1, new Float64Array( 2 ), 1, 0 );
	}, TypeError );
});

test( 'strided: matches fixture novec_4x3_n1_1 on unit stride', function t() {
	const tc = findCase( 'novec_4x3_n1_1' );
	const M = 4;
	const N = 3;
	const a = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const d = new Float64Array( [ 1, 1, 1 ] );
	const sva = initialSva( a, M, N );
	const V = new Float64Array( 1 );
	const work = new Float64Array( M );
	const info = stridedFn( 'no-v', M, N, 1, a, 1, M, 0, d, 1, 0, sva, 1, 0, 0, V, 1, 1, 0, EPS, SFMIN, TOL, 5, work, 1, 0 );
	assertArrayClose( a, tc.a, 1e-12, 'a' );
	assertArrayClose( d, tc.d, 1e-12, 'd' );
	assertArrayClose( sva, tc.sva, 1e-12, 'sva' );
	assert.equal( info, tc.info, 'info' );
});

test( 'strided: honors offsetA into a larger A buffer (apply_4x3_n1_1)', function t() {
	let i;
	const tc = findCase( 'apply_4x3_n1_1' );
	const M = 4;
	const N = 3;
	const padA = 7;
	const a = new Float64Array( padA + ( M * N ) );
	const src = [ 2, 1, 0, 0, 1, 2, 1, 0, 0, 1, 2, 1 ];
	for ( i = 0; i < src.length; i++ ) {
		a[ padA + i ] = src[ i ];
	}
	const d = new Float64Array( [ 1, 1, 1 ] );
	const sva = new Float64Array( [ Math.sqrt( 5 ), Math.sqrt( 6 ), Math.sqrt( 6 ) ] );
	const V = new Float64Array( 9 );
	V[ 0 ] = 1;
	V[ 4 ] = 1;
	V[ 8 ] = 1;
	const work = new Float64Array( M );
	const info = stridedFn( 'apply-v', M, N, 1, a, 1, M, padA, d, 1, 0, sva, 1, 0, 3, V, 1, 3, 0, EPS, SFMIN, TOL, 3, work, 1, 0 );
	const aView = new Float64Array( M * N );
	for ( i = 0; i < M * N; i++ ) {
		aView[ i ] = a[ padA + i ];
	}
	assertArrayClose( aView, tc.a, 1e-12, 'a' );
	assertArrayClose( V, tc.v, 1e-12, 'v' );
	assertArrayClose( d, tc.d, 1e-12, 'd' );
	assertArrayClose( sva, tc.sva, 1e-12, 'sva' );
	assert.equal( info, tc.info, 'info' );
	for ( i = 0; i < padA; i++ ) {
		assert.equal( a[ i ], 0, 'pad[' + i + '] untouched' );
	}
});

test( 'strided: non-unit strideD and strideSVA with offsets', function t() {
	let i;
	const tc = findCase( 'novec_4x3_n1_1' );
	const M = 4;
	const N = 3;
	const a = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const d = new Float64Array( 1 + ( N * 2 ) );
	for ( i = 0; i < N; i++ ) {
		d[ 1 + ( i * 2 ) ] = 1;
	}
	const sva = new Float64Array( 2 + ( N * 3 ) );
	const sv0 = initialSva( a, M, N );
	for ( i = 0; i < N; i++ ) {
		sva[ 2 + ( i * 3 ) ] = sv0[ i ];
	}
	const V = new Float64Array( 1 );
	const work = new Float64Array( M );
	const info = stridedFn( 'no-v', M, N, 1, a, 1, M, 0, d, 2, 1, sva, 3, 2, 0, V, 1, 1, 0, EPS, SFMIN, TOL, 5, work, 1, 0 );
	assertArrayClose( a, tc.a, 1e-12, 'a' );
	for ( i = 0; i < N; i++ ) {
		assertClose( d[ 1 + ( i * 2 ) ], tc.d[ i ], 1e-12, 'd[' + i + ']' );
		assertClose( sva[ 2 + ( i * 3 ) ], tc.sva[ i ], 1e-12, 'sva[' + i + ']' );
	}
	assert.equal( d[ 0 ], 0, 'd[0] untouched' );
	assert.equal( sva[ 0 ], 0, 'sva[0] untouched' );
	assert.equal( sva[ 1 ], 0, 'sva[1] untouched' );
	assert.equal( info, tc.info, 'info' );
});

test( 'strided: work at a nonzero offset (novec_4x3_n1_1)', function t() {
	let i;
	const tc = findCase( 'novec_4x3_n1_1' );
	const M = 4;
	const N = 3;
	const a = new Float64Array( [ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 ] );
	const d = new Float64Array( [ 1, 1, 1 ] );
	const sva = initialSva( a, M, N );
	const V = new Float64Array( 1 );
	const work = new Float64Array( 3 + ( M * 2 ) );
	for ( i = 0; i < work.length; i++ ) {
		work[ i ] = -7;
	}
	const info = stridedFn( 'no-v', M, N, 1, a, 1, M, 0, d, 1, 0, sva, 1, 0, 0, V, 1, 1, 0, EPS, SFMIN, TOL, 5, work, 1, 3 );
	assertArrayClose( a, tc.a, 1e-12, 'a' );
	assertArrayClose( d, tc.d, 1e-12, 'd' );
	assertArrayClose( sva, tc.sva, 1e-12, 'sva' );
	assert.equal( info, tc.info, 'info' );
	assert.equal( work[ 0 ], -7, 'work[0] untouched' );
	assert.equal( work[ 1 ], -7, 'work[1] untouched' );
	assert.equal( work[ 2 ], -7, 'work[2] untouched' );
});

test( 'strided: offsetV into a larger V buffer (vec_5x4_n1_2)', function t() {
	let i;
	const tc = findCase( 'vec_5x4_n1_2' );
	const M = 5;
	const N = 4;
	const a = new Float64Array( 20 );
	for ( i = 1; i <= 20; i++ ) {
		a[ i - 1 ] = ( ( i * 7 ) % 11 ) - 5.0;
	}
	const d = new Float64Array( [ 1, 1, 1, 1 ] );
	const sva = initialSva( a, M, N );
	const padV = 5;
	const V = new Float64Array( padV + ( N * N ) );
	V[ padV + 0 ] = 1;
	V[ padV + 5 ] = 1;
	V[ padV + 10 ] = 1;
	V[ padV + 15 ] = 1;
	const work = new Float64Array( M );
	const info = stridedFn( 'compute-v', M, N, 2, a, 1, M, 0, d, 1, 0, sva, 1, 0, 0, V, 1, N, padV, EPS, SFMIN, TOL, 5, work, 1, 0 );
	assertArrayClose( a, tc.a, 1e-11, 'a' );
	assertArrayClose( d, tc.d, 1e-11, 'd' );
	assertArrayClose( sva, tc.sva, 1e-11, 'sva' );
	assert.equal( info, tc.info, 'info' );
	const vView = new Float64Array( N * N );
	for ( i = 0; i < N * N; i++ ) {
		vView[ i ] = V[ padV + i ];
	}
	assertArrayClose( vView, tc.v, 1e-11, 'v' );
	for ( i = 0; i < padV; i++ ) {
		assert.equal( V[ i ], 0, 'V pad[' + i + '] untouched' );
	}
});

test( 'strided: work shorter than the reference minimum M throws RangeError; at exactly M (NaN-poisoned, offset) the result matches an ample workspace', function t() {
	const M = 7;
	const N = 4;
	const off = 3;
	let ample;
	let exact;
	let i;

	/**
	* Runs dgsvj1 on a fixed M-by-N matrix with the given workspace.
	*
	* @private
	* @param {Float64Array} work - workspace
	* @param {NonNegativeInteger} ow - workspace offset
	* @returns {Object} outputs
	*/
	function run( work, ow ) {
		const A = new Float64Array( M * N );
		const Av = A;
		const d = new Float64Array( N );
		const dv = d;
		const sva = new Float64Array( N );
		const V = new Float64Array( N * N );
		const Vv = V;
		let j;
		let k;
		for ( k = 0; k < Av.length; k++ ) {
			Av[ k ] = Math.sin( ( 3 * k ) + 1 ) + ( ( k % 5 ) * 0.25 );
		}
		for ( j = 0; j < N; j++ ) {
			dv[ 1 * j ] = 1.0;
			Vv[ 1 * ( j + ( j * N ) ) ] = 1.0;
			sva[ j ] = 0.0;
			for ( k = 0; k < 1 * M; k++ ) {
				sva[ j ] += Av[ ( 1 * j * M ) + k ] * Av[ ( 1 * j * M ) + k ];
			}
			sva[ j ] = Math.sqrt( sva[ j ] );
		}
		const info = stridedFn( 'compute-v', M, N, 2, A, 1, M, 0, d, 1, 0, sva, 1, 0, N, V, 1, N, 0, EPS, SFMIN, TOL, 3, work, 1, ow );
		return {
			'info': info,
			'A': Array.from( Av ),
			'd': Array.from( dv ),
			'sva': Array.from( sva ),
			'V': Array.from( Vv )
		};
	}

	assert.throws( function bad() {
		run( new Float64Array( off + M - 1 ), off );
	}, RangeError );
	ample = run( new Float64Array( M + 20 ), 0 );
	const work = new Float64Array( off + M );
	const wv = work;
	for ( i = 0; i < wv.length; i++ ) {
		wv[ i ] = NaN;
	}
	exact = run( work, off );
	assert.deepEqual( exact, ample, 'same result at the minimum' );
	assert.ok( Number.isNaN( wv[ 0 ] ), 'nothing written before the offset' );
	for ( i = 0; i < ample.sva.length; i++ ) {
		assert.ok( Number.isFinite( ample.sva[ i ] ), 'finite' );
	}
});

test( 'strided: matches the reference (A, V, D, SVA, INFO) bit for bit on every ref* fixture (fast rotations, Gram-Schmidt steps, the MXSINJ convergence test), at nonzero offsets and strides', function t() { // eslint-disable-line max-len
	const cases = fixture.filter( function ref( tc ) {
		return tc.name.indexOf( 'ref' ) === 0;
	});
	let info;
	let tc;
	let k;
	let i;
	assert.equal( cases.length, 4, 'number of reference cases' );
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		const a = new Float64Array( 2 + tc.a0.length ).fill( NaN );
		a.set( tc.a0, 2 );
		const d = new Float64Array( 1 + ( 2 * tc.N ) ).fill( NaN );
		const sva = new Float64Array( 3 + tc.N + 1 ).fill( NaN );
		sva.set( tc.sva0, 3 );
		const V = new Float64Array( 1 + tc.v0.length ).fill( NaN );
		V.set( tc.v0, 1 );
		for ( i = 0; i < tc.N; i++ ) {
			d[ 1 + ( 2 * i ) ] = tc.d0[ i ];
		}
		info = stridedFn( 'compute-v', tc.M, tc.N, tc.n1, a, 1, tc.M, 2, d, 2, 1, sva, 1, 3, 0, V, 1, tc.N, 1, tc.eps, SFMIN, tc.tol, tc.nsweep, new Float64Array( tc.M ), 1, 0 ); // eslint-disable-line max-len
		assert.equal( info, tc.info, tc.name + ': info' );
		assert.deepEqual( Array.from( a.subarray( 2 ) ), tc.a, tc.name + ': A' );
		assert.deepEqual( Array.from( d ).filter( function odd( v, j ) {
			return j % 2 === 1;
		}), tc.d, tc.name + ': d' );
		assert.deepEqual( Array.from( sva.subarray( 3, 3 + tc.N ) ), tc.sva, tc.name + ': sva' );
		assert.deepEqual( Array.from( V.subarray( 1 ) ), tc.v, tc.name + ': V' );
		assert.ok( Number.isNaN( a[ 1 ] ) && Number.isNaN( sva[ 2 ] ) && Number.isNaN( sva[ 3 + tc.N ] ) && Number.isNaN( V[ 0 ] ) && Number.isNaN( d[ 0 ] ), tc.name + ': nothing written outside the arrays' ); // eslint-disable-line max-len
	}
});
