/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-lines, max-lines-per-function */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarf from '../../zlarf/lib/base.js';
import zlarf1l from './../lib/strided.js';
import wrapper from './../lib/zlarf1l.js';
import base from './../lib/base.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zlarf1l_signed_zeros_left from './fixtures/zlarf1l_signed_zeros_left.json' with { type: 'json' };
import zlarf1l_signed_zeros_right from './fixtures/zlarf1l_signed_zeros_right.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const fixture = readFileSync( path.join( fixtureDir, 'zlarf1l.jsonl' ), 'utf8' ).trim().split( '\n' ).map( parseLine );

const G = [ 999.0, 999.0 ];
const Z = [ 0.0, 0.0 ];
const TAU = [ 1.2, -0.4 ];
const V4 = [ [ 0.2, 0.3 ], [ -0.5, 0.1 ], [ 0.4, -0.6 ], G ];
const V3 = [ [ 0.5, 0.5 ], [ -0.3, 0.2 ], G ];
const VTRIM = [ Z, Z, [ 0.3, -0.2 ], [ 0.1, 0.4 ], G ];

// Inputs of the cases in test/fortran/test_zlarf1l.f90 (v in logical order; its last element is the unread slot):
const CASES = [
	[ 'left_4x3', 'left', 4, 3, V4, 1, TAU, 1 ],
	[ 'right_3x4', 'right', 3, 4, V4, 1, TAU, 2 ],
	[ 'left_3x2_incv2', 'left', 3, 2, V3, 2, [ 1.5, 0.3 ], 3 ],
	[ 'right_2x3_incv2', 'right', 2, 3, V3, 2, [ 1.5, 0.3 ], 4 ],
	[ 'tau_zero', 'left', 3, 2, V3, 1, Z, 5 ],
	[ 'tau_real', 'right', 3, 3, V3, 1, [ 1.6, 0.0 ], 6 ],
	[ 'left_trim', 'left', 5, 3, VTRIM, 1, TAU, 7 ],
	[ 'right_trim', 'right', 3, 5, VTRIM, 1, TAU, 8 ],
	[ 'left_lastv1', 'left', 3, 3, [ Z, Z, G ], 1, TAU, 9 ],
	[ 'right_lastv1', 'right', 3, 3, [ Z, Z, G ], 1, TAU, 10 ],
	[ 'left_m1', 'left', 1, 3, [ G ], 1, TAU, 11 ],
	[ 'right_n1', 'right', 3, 1, [ G ], 1, TAU, 12 ],
	[ 'right_n1_tau2', 'right', 3, 1, [ G ], 1, [ 0.6, 0.9 ], 13 ]
];


// FUNCTIONS //

/**
* Parses a JSONL line.
*
* @private
* @param {string} line - JSONL line
* @returns {Object} parsed object
*/
function parseLine( line ) {
	return JSON.parse( line );
}

/**
* Returns the fixture case with a given name.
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
* Asserts that two arrays agree to a relative tolerance.
*
* @private
* @param {ArrayLikeObject} actual - actual values
* @param {ArrayLikeObject} expected - expected values
* @param {number} tol - relative tolerance
* @param {string} msg - message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let relErr;
	let i;
	assert.strictEqual( actual.length, expected.length, msg + ': length' );
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) );
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Builds the column-major M-by-N test matrix the Fortran test uses.
*
* @private
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - columns
* @param {integer} seed - case seed
* @returns {Float64Array} interleaved re/im values
*/
function matrix( M, N, seed ) {
	const out = [];
	let i;
	let j;
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= M; i++ ) {
			out.push( Number( ( ( i * 0.7 ) - ( j * 0.3 ) + ( seed * 0.11 ) ).toFixed( 4 ) ) );
			out.push( Number( ( ( i * 0.2 ) + ( j * 0.5 ) - ( seed * 0.07 ) ).toFixed( 4 ) ) );
		}
	}
	return new Complex128Array( out );
}

/**
* Stores a logical vector with a stride, filling the unused slots with NaN.
*
* @private
* @param {Array} vals - logical elements, each `[ re, im ]`
* @param {integer} stride - stride (complex elements)
* @returns {Object} `{ v, offset }`
*/
function vector( vals, stride ) {
	const n = vals.length;
	const len = Math.max( 1, 1 + ( ( n - 1 ) * Math.abs( stride ) ) );
	const v = new Complex128Array( len );
	const vv = reinterpret( v, 0 );
	let k;
	vv.fill( NaN );
	const offset = ( stride < 0 ) ? ( n - 1 ) * -stride : 0;
	for ( k = 0; k < n; k++ ) {
		vv[ 2 * ( offset + ( k * stride ) ) ] = vals[ k ][ 0 ];
		vv[ ( 2 * ( offset + ( k * stride ) ) ) + 1 ] = vals[ k ][ 1 ];
	}
	return {
		'v': v,
		'offset': offset
	};
}

/**
* Runs one Fortran case through the strided interface.
*
* @private
* @param {Array} c - case
* @param {Object} [opts] - overrides: `stride`, `garbage`
* @returns {Object} `{ C, v }`
*/
function run( c, opts ) {
	const o = opts || {};
	const vals = c[ 4 ].slice();
	if ( o.garbage ) {
		vals[ vals.length - 1 ] = o.garbage;
	}
	const stride = o.stride || c[ 5 ];
	const V = vector( vals, stride );
	const C = matrix( c[ 2 ], c[ 3 ], c[ 7 ] );
	const tau = new Complex128Array( c[ 6 ] );
	const WORK = new Complex128Array( Math.max( c[ 2 ], c[ 3 ] ) );
	zlarf1l( c[ 1 ], c[ 2 ], c[ 3 ], V.v, stride, V.offset, tau, 0, C, 1, c[ 2 ], 0, WORK, 1, 0 );
	return {
		'C': reinterpret( C, 0 ),
		'v': reinterpret( V.v, 0 )
	};
}


// TESTS //

test( 'zlarf1l matches the reference for every fixture case', function t() {
	let out;
	let tc;
	let i;
	for ( i = 0; i < CASES.length; i++ ) {
		tc = findCase( CASES[ i ][ 0 ] );
		out = run( CASES[ i ] );
		assertArrayClose( out.C, tc.C, 1e-14, CASES[ i ][ 0 ] + ': C' );

		// V is never written (the reference leaves it unchanged):
		assert.deepStrictEqual( Array.from( out.v ), Array.from( reinterpret( vector( CASES[ i ][ 4 ], CASES[ i ][ 5 ] ).v, 0 ) ), CASES[ i ][ 0 ] + ': v' );
		assert.deepStrictEqual( tc.v.slice( -2 ), [ 999.0, 999.0 ], CASES[ i ][ 0 ] + ': reference v(lastv)' );
	}
});

test( 'zlarf1l never reads v(lastv): a NaN there leaves every result unchanged', function t() {
	let out;
	let tc;
	let i;
	for ( i = 0; i < CASES.length; i++ ) {
		tc = findCase( CASES[ i ][ 0 ] );
		out = run( CASES[ i ], {
			'garbage': [ NaN, NaN ]
		});
		assertArrayClose( out.C, tc.C, 1e-14, CASES[ i ][ 0 ] + ': C' );
	}
});

test( 'zlarf1l agrees with zlarf given v(lastv) = 1', function t() {
	let WORK;
	let ref;
	let out;
	let tau;
	let C;
	let c;
	let V;
	let i;
	for ( i = 0; i < CASES.length; i++ ) {
		c = CASES[ i ];
		out = run( c );
		V = vector( c[ 4 ].slice( 0, -1 ).concat( [ [ 1.0, 0.0 ] ] ), c[ 5 ] );
		C = matrix( c[ 2 ], c[ 3 ], c[ 7 ] );
		tau = new Complex128Array( c[ 6 ] );
		WORK = new Complex128Array( Math.max( c[ 2 ], c[ 3 ] ) );
		zlarf( c[ 1 ], c[ 2 ], c[ 3 ], V.v, c[ 5 ], V.offset, tau, 0, C, 1, c[ 2 ], 0, WORK, 1, 0 );
		ref = reinterpret( C, 0 );
		assertArrayClose( out.C, ref, 1e-13, c[ 0 ] + ': vs zlarf' );
	}
});

test( 'zlarf1l: a negative stride addresses the same logical vector (v(1) at offsetV, v(lastv) unread)', function t() {
	let out;
	let tc;
	let i;
	for ( i = 0; i < CASES.length; i++ ) {
		tc = findCase( CASES[ i ][ 0 ] );
		out = run( CASES[ i ], {
			'stride': -CASES[ i ][ 5 ]
		});
		assertArrayClose( out.C, tc.C, 1e-14, CASES[ i ][ 0 ] + ': C' );
		out = run( CASES[ i ], {
			'stride': -3,
			'garbage': [ NaN, NaN ]
		});
		assertArrayClose( out.C, tc.C, 1e-14, CASES[ i ][ 0 ] + ': C (stride -3)' );
	}
});

test( 'zlarf1l: lastc trimming leaves the zero columns (left) or rows (right) untouched', function t() {
	const v = new Complex128Array( [ 0.5, 0.5, -0.3, 0.2, NaN, NaN ] );
	const tau = new Complex128Array( [ 0.8, 0.6 ] );
	let WORK;
	let Cv;
	let C;
	let i;
	let j;

	// Left: 3x4 with columns 3 and 4 zero.
	C = new Complex128Array( 12 );
	Cv = reinterpret( C, 0 );
	for ( j = 0; j < 2; j++ ) {
		for ( i = 0; i < 3; i++ ) {
			Cv[ 2 * ( i + ( 3 * j ) ) ] = Number( ( ( 0.3 * ( i + 1 ) ) + j ).toFixed( 4 ) );
			Cv[ ( 2 * ( i + ( 3 * j ) ) ) + 1 ] = Number( ( ( 0.1 * ( j + 1 ) ) - ( 0.2 * i ) ).toFixed( 4 ) );
		}
	}
	WORK = new Complex128Array( 4 );
	zlarf1l( 'left', 3, 4, v, 1, 0, tau, 0, C, 1, 3, 0, WORK, 1, 0 );
	assertArrayClose( Cv, findCase( 'left_lastc' ).C, 1e-14, 'left_lastc' );

	// Right: 4x3 with rows 3 and 4 zero.
	C = new Complex128Array( 12 );
	Cv = reinterpret( C, 0 );
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i < 2; i++ ) {
			Cv[ 2 * ( i + ( 4 * j ) ) ] = Number( ( ( 0.3 * ( i + 1 ) ) + j ).toFixed( 4 ) );
			Cv[ ( 2 * ( i + ( 4 * j ) ) ) + 1 ] = Number( ( ( 0.1 * ( j + 1 ) ) - ( 0.2 * i ) ).toFixed( 4 ) );
		}
	}
	WORK = new Complex128Array( 4 );
	zlarf1l( 'right', 4, 3, v, 1, 0, tau, 0, C, 1, 4, 0, WORK, 1, 0 );
	assertArrayClose( Cv, findCase( 'right_lastc' ).C, 1e-14, 'right_lastc' );
});

test( 'zlarf1l: M = 0 and N = 0 return C unchanged', function t() {
	const tau = new Complex128Array( TAU );
	const WORK = new Complex128Array( 4 );
	const v = new Complex128Array( 4 );
	let out;
	let C;

	C = new Complex128Array( [ 1.0, 2.0 ] );
	out = zlarf1l( 'left', 0, 3, v, 1, 0, tau, 0, C, 1, 1, 0, WORK, 1, 0 );
	assert.strictEqual( out, C, 'returns C' );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), [ 1.0, 2.0 ], 'M = 0' );
	C = new Complex128Array( [ 1.0, 2.0 ] );
	zlarf1l( 'right', 3, 0, v, 1, 0, tau, 0, C, 1, 3, 0, WORK, 1, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), [ 1.0, 2.0 ], 'N = 0' );
	assert.deepStrictEqual( findCase( 'm_zero' ).C, [ 0.0 ], 'fixture: M = 0' );
	assert.deepStrictEqual( findCase( 'n_zero' ).C, [ 0.0 ], 'fixture: N = 0' );
});

test( 'zlarf1l: tau at an offset and C, WORK at offsets with general strides', function t() {
	const c = CASES[ 1 ]; // right_3x4
	const tc = findCase( c[ 0 ] );
	const M = c[ 2 ];
	const N = c[ 3 ];
	const tau = new Complex128Array( [ NaN, NaN, c[ 6 ][ 0 ], c[ 6 ][ 1 ] ] );
	const src = reinterpret( matrix( M, N, c[ 7 ] ), 0 );
	const V = vector( c[ 4 ], 1 );
	const WORK = new Complex128Array( M + 2 );
	let out;
	let Cv;
	let C;
	let i;
	let j;

	// Row-major storage with a padded leading dimension (6) and offset 2:
	C = new Complex128Array( 2 + ( 6 * M ) );
	Cv = reinterpret( C, 0 );
	for ( i = 0; i < M; i++ ) {
		for ( j = 0; j < N; j++ ) {
			Cv[ 2 * ( 2 + ( i * 6 ) + j ) ] = src[ 2 * ( i + ( j * M ) ) ];
			Cv[ ( 2 * ( 2 + ( i * 6 ) + j ) ) + 1 ] = src[ ( 2 * ( i + ( j * M ) ) ) + 1 ];
		}
	}
	zlarf1l( c[ 1 ], M, N, V.v, 1, 0, tau, 1, C, 6, 1, 2, WORK, 1, 2 );
	out = [];
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out.push( Cv[ 2 * ( 2 + ( i * 6 ) + j ) ] );
			out.push( Cv[ ( 2 * ( 2 + ( i * 6 ) + j ) ) + 1 ] );
		}
	}
	assertArrayClose( out, tc.C, 1e-14, 'row-major, offsets' );
});

test( 'zlarf1l: the layout wrapper (column-major and row-major) matches the reference', function t() {
	const c = CASES[ 0 ]; // left_4x3
	const tc = findCase( c[ 0 ] );
	const M = c[ 2 ];
	const N = c[ 3 ];
	const tau = new Complex128Array( c[ 6 ] );
	const src = reinterpret( matrix( M, N, c[ 7 ] ), 0 );
	let out;
	let Cv;
	let C;
	let V;
	let i;
	let j;

	V = vector( c[ 4 ], 1 );
	C = matrix( M, N, c[ 7 ] );
	wrapper( 'column-major', c[ 1 ], M, N, V.v, 1, tau, C, M, null );
	assertArrayClose( reinterpret( C, 0 ), tc.C, 1e-14, 'column-major' );

	// Row-major, negative stride: the wrapper's offset puts v(1) at the end of the buffer.
	V = vector( c[ 4 ], -1 );
	C = new Complex128Array( M * N );
	Cv = reinterpret( C, 0 );
	for ( i = 0; i < M; i++ ) {
		for ( j = 0; j < N; j++ ) {
			Cv[ 2 * ( ( i * N ) + j ) ] = src[ 2 * ( i + ( j * M ) ) ];
			Cv[ ( 2 * ( ( i * N ) + j ) ) + 1 ] = src[ ( 2 * ( i + ( j * M ) ) ) + 1 ];
		}
	}
	wrapper( 'row-major', c[ 1 ], M, N, V.v, -1, tau, C, N, new Complex128Array( N ) );
	out = [];
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			out.push( Cv[ 2 * ( ( i * N ) + j ) ] );
			out.push( Cv[ ( 2 * ( ( i * N ) + j ) ) + 1 ] );
		}
	}
	assertArrayClose( out, tc.C, 1e-14, 'row-major, stride -1' );
});

test( 'zlarf1l: the base kernel is the one the strided interface calls', function t() {
	const c = CASES[ 2 ];
	const tc = findCase( c[ 0 ] );
	const V = vector( c[ 4 ], c[ 5 ] );
	const C = matrix( c[ 2 ], c[ 3 ], c[ 7 ] );
	base( c[ 1 ], c[ 2 ], c[ 3 ], V.v, c[ 5 ], V.offset, new Complex128Array( c[ 6 ] ), 0, C, 1, c[ 2 ], 0, new Complex128Array( c[ 3 ] ), 1, 0 );
	assertArrayClose( reinterpret( C, 0 ), tc.C, 1e-14, c[ 0 ] );
});

test( 'zlarf1l: argument validation', function t() {
	const v = new Complex128Array( 4 );
	const tau = new Complex128Array( 1 );
	const C = new Complex128Array( 4 );
	const W = new Complex128Array( 4 );
	assert.throws( function throws() {
		zlarf1l( 'invalid', 2, 2, v, 1, 0, tau, 0, C, 1, 2, 0, W, 1, 0 );
	}, TypeError );
	assert.throws( function throws() {
		zlarf1l( 'left', -1, 2, v, 1, 0, tau, 0, C, 1, 2, 0, W, 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zlarf1l( 'left', 2, -1, v, 1, 0, tau, 0, C, 1, 2, 0, W, 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zlarf1l( 'left', 2, 2, v, 1, 0, tau, 0, C, 1, 2, 0, W, 2, 0 );
	}, RangeError );
	assert.throws( function throws() {
		zlarf1l( 'left', 2, 3, v, 1, 0, tau, 0, C, 1, 2, 0, new Complex128Array( 2 ), 1, 0 );
	}, RangeError );
});

test( 'zlarf1l: base returns C unchanged when M or N is zero', function t() {
	const C = new Complex128Array( [ 7.25, 1.0, -3.0, 2.0 ] );
	const before = Array.from( reinterpret( C, 0 ) );
	const tau = new Complex128Array( [ 1.5, 0.3 ] );
	const v = new Complex128Array( [ 0.5, 0.5, 1.0, 0.0 ] );
	base( 'left', 0, 2, v, 1, 0, tau, 0, C, 1, 1, 0, new Complex128Array( 2 ), 1, 0 );
	base( 'right', 2, 0, v, 1, 0, tau, 0, C, 1, 2, 0, new Complex128Array( 2 ), 1, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), before );
});

/**
* Runs one Fortran case on poisoned storage: `v` (stride 1) is followed by two copies of `vpad`, `C` has a padding row (LDC = M+1) and a padding column, both holding 5.0, `WORK` holds 5.0 and is two elements longer than required, and the listed rows (left) or columns (right) of `C` are NaN.
*
* @private
* @param {Array} c - case
* @param {Object} opts - `vpad` (number), `nan` (0-based rows or columns), optional `garbage` for the unread slot
* @returns {Object} `{ C, pad, tail }`: the logical C, the C padding, and the WORK tail
*/
function runPadded( c, opts ) {
	const side = c[ 1 ];
	const M = c[ 2 ];
	const N = c[ 3 ];
	const LDC = M + 1;
	const vals = c[ 4 ].slice();
	const src = reinterpret( matrix( M, N, c[ 7 ] ), 0 );
	const nW = ( side === 'left' ) ? N : M;
	const v = new Complex128Array( vals.length + 2 );
	const C = new Complex128Array( LDC * ( N + 1 ) );
	const WORK = new Complex128Array( nW + 2 );
	const vv = reinterpret( v, 0 );
	const Cv = reinterpret( C, 0 );
	const Wv = reinterpret( WORK, 0 );
	const out = [];
	const pad = [];
	let poison;
	let k;
	let i;
	let j;
	if ( opts.garbage ) {
		vals[ vals.length - 1 ] = opts.garbage;
	}
	vv.fill( opts.vpad );
	for ( k = 0; k < vals.length; k++ ) {
		vv[ 2 * k ] = vals[ k ][ 0 ];
		vv[ ( 2 * k ) + 1 ] = vals[ k ][ 1 ];
	}
	Cv.fill( 5.0 );
	Wv.fill( 5.0 );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			poison = opts.nan.indexOf( ( side === 'left' ) ? i : j ) >= 0;
			Cv[ 2 * ( i + ( j * LDC ) ) ] = ( poison ) ? NaN : src[ 2 * ( i + ( j * M ) ) ];
			Cv[ ( 2 * ( i + ( j * LDC ) ) ) + 1 ] = ( poison ) ? NaN : src[ ( 2 * ( i + ( j * M ) ) ) + 1 ];
		}
	}
	zlarf1l( side, M, N, v, 1, 0, new Complex128Array( c[ 6 ] ), 0, C, 1, LDC, 0, WORK, 1, 0 );
	for ( j = 0; j <= N; j++ ) {
		for ( i = 0; i <= M; i++ ) {
			if ( i < M && j < N ) {
				out.push( Cv[ 2 * ( i + ( j * LDC ) ) ], Cv[ ( 2 * ( i + ( j * LDC ) ) ) + 1 ] );
			} else {
				pad.push( Cv[ 2 * ( i + ( j * LDC ) ) ], Cv[ ( 2 * ( i + ( j * LDC ) ) ) + 1 ] );
			}
		}
	}
	return {
		'C': out,
		'pad': pad,
		'tail': Array.from( Wv.slice( 2 * nW ) )
	};
}

/**
* Asserts that a padded run matches a fixture case: NaN where `C` was poisoned, the reference elsewhere, and the padding of `C` and `WORK` untouched.
*
* @private
* @param {Array} c - case
* @param {Object} out - result of `runPadded`
* @param {Array} nan - poisoned rows (left) or columns (right)
* @param {string} msg - message
*/
function assertPadded( c, out, nan, msg ) {
	const expected = findCase( c[ 0 ] ).C;
	const M = c[ 2 ];
	let k;
	for ( k = 0; k < expected.length; k += 2 ) {
		if ( nan.indexOf( ( c[ 1 ] === 'left' ) ? ( k / 2 ) % M : Math.floor( k / ( 2 * M ) ) ) >= 0 ) {
			assert.ok( Number.isNaN( out.C[ k ] ) && Number.isNaN( out.C[ k + 1 ] ), msg + ': poisoned element ' + ( k / 2 ) + ' stays NaN' );
		} else {
			assertArrayClose( out.C.slice( k, k + 2 ), expected.slice( k, k + 2 ), 1e-14, msg + ': element ' + ( k / 2 ) );
		}
	}
	assert.ok( out.pad.every( isSentinel ), msg + ': C padding untouched' );
	assert.deepStrictEqual( out.tail, [ 5.0, 5.0, 5.0, 5.0 ], msg + ': WORK past its required length untouched' );
}

/**
* Tests whether a value is the padding sentinel.
*
* @private
* @param {number} x - value
* @returns {boolean} boolean
*/
function isSentinel( x ) {
	return x === 5.0;
}

test( 'zlarf1l: nothing past the end of v, C or WORK is read or written (zero or non-zero padding)', function t() {
	let i;
	for ( i = 0; i < CASES.length; i++ ) {
		assertPadded( CASES[ i ], runPadded( CASES[ i ], {
			'vpad': 0.0,
			'nan': []
		}), [], CASES[ i ][ 0 ] + ', zero padding' );
		assertPadded( CASES[ i ], runPadded( CASES[ i ], {
			'vpad': 7.0,
			'nan': []
		}), [], CASES[ i ][ 0 ] + ', non-zero padding' );
	}
});

test( 'zlarf1l: a zero in the unread unit slot is never read', function t() {
	let i;
	for ( i = 0; i < CASES.length; i++ ) {
		assertPadded( CASES[ i ], runPadded( CASES[ i ], {
			'vpad': 0.0,
			'nan': [],
			'garbage': [ 0.0, 0.0 ]
		}), [], CASES[ i ][ 0 ] );
	}
});

test( 'zlarf1l: rows (left) or columns (right) of C facing trimmed zeros of v are never read', function t() {
	const nan = [ 0, 1 ];
	assertPadded( CASES[ 6 ], runPadded( CASES[ 6 ], {
		'vpad': 0.0,
		'nan': nan
	}), nan, 'left_trim' );
	assertPadded( CASES[ 7 ], runPadded( CASES[ 7 ], {
		'vpad': 0.0,
		'nan': nan
	}), nan, 'right_trim' );
});

test( 'zlarf1l: v(1:lastv-1) = 0 with a zero in the unit slot scales row lastv by 1 - tau exactly (Inf stays infinite)', function t() {
	// H = I - tau*e(3)*e(3)^H, so H*C scales row 3 by 1 - tau = -0.2+0.4i and leaves the other rows alone. The scan must stop at the unit slot (it holds 0 here, as do the slots past it): ZSCAL maps Inf+0i to -Inf+Inf*i, while C - tau*C would give NaN.
	const v = new Complex128Array( 5 );
	const tau = new Complex128Array( [ 1.2, -0.4 ] );
	const C = new Complex128Array( [ 1.0, 2.0, 3.0, -1.0, Infinity, 0.0, -2.0, 0.5, 4.0, 1.5, Infinity, 0.0 ] );
	zlarf1l( 'left', 3, 2, v, 1, 0, tau, 0, C, 1, 3, 0, new Complex128Array( 2 ), 1, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( C, 0 ) ), [ 1.0, 2.0, 3.0, -1.0, -Infinity, Infinity, -2.0, 0.5, 4.0, 1.5, -Infinity, Infinity ] );
});

test( 'zlarf1l: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	// An order-1 reflector scales C by ONE - TAU: ONE is complex, so TAU = ( 0.5, +0 ) gives ( 0.5, +0 ), not ( 0.5, -0 )
	const v = new Complex128Array( [ 999, 999 ] );
	const tau = new Complex128Array( [ 0.5, 0 ] );
	const WORK = new Complex128Array( 3 );
	let C = new Complex128Array( [ -0, 2, 3, -0, -0, -2 ] );
	base( 'left', 1, 3, v, 1, 0, tau, 0, C, 1, 1, 0, WORK, 1, 0 );
	assertReference( reinterpret( C, 0 ), zlarf1l_signed_zeros_left.C, 'left' );

	C = new Complex128Array( [ -0, 2, 3, -0, -0, -2 ] );
	base( 'right', 3, 1, v, 1, 0, tau, 0, C, 1, 3, 0, WORK, 1, 0 );
	assertReference( reinterpret( C, 0 ), zlarf1l_signed_zeros_right.C, 'right' );
});
