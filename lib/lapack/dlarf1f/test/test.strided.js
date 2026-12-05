/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dlarf from './../../dlarf/lib/base.js';
import dlarf1f from './../lib/strided.js';
import base from './../lib/base.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const raw = readFileSync( path.join( fixtureDir, 'dlarf1f.jsonl' ), 'utf8' );
const lines = raw.trim().split( '\n' );
const fixture = lines.map( parseLine );

// Inputs of each fixture case (test/fortran/test_dlarf1f.f90). `null` is the implicit unit element, which holds 999 in storage.
const CASES = {
	'left_4x3': [ 'left', 4, 3, 1, 1.2, [ null, 0.5, -0.25, 0.75 ], '' ],
	'right_3x4': [ 'right', 3, 4, 1, 0.9, [ null, 0.4, -0.6, 0.3 ], '' ],
	'left_incv2': [ 'left', 4, 3, 2, 1.2, [ null, 0.5, -0.25, 0.75 ], '' ],
	'right_incv3': [ 'right', 3, 4, 3, 0.9, [ null, 0.4, -0.6, 0.3 ], '' ],
	'tau_zero': [ 'left', 3, 3, 1, 0.0, [ null, 0.5, 0.25 ], '' ],
	'left_lastv_trim': [ 'left', 5, 3, 1, 1.1, [ null, 0.5, -0.7, 0.0, 0.0 ], '' ],
	'right_lastv_trim': [ 'right', 3, 5, 1, 1.3, [ null, -0.5, 0.0, 0.0, 0.0 ], '' ],
	'left_lastv1': [ 'left', 4, 3, 1, 1.7, [ null, 0.0, 0.0, 0.0 ], '' ],
	'right_lastv1': [ 'right', 3, 4, 1, 1.7, [ null, 0.0, 0.0, 0.0 ], '' ],
	'left_lastc_trim': [ 'left', 4, 4, 1, 1.2, [ null, 0.5, -0.25, 0.75 ], 'cols' ],
	'right_lastc_trim': [ 'right', 4, 4, 1, 0.8, [ null, 0.5, -0.25, 0.75 ], 'rows' ],
	'left_m1': [ 'left', 1, 3, 1, 0.6, [ null ], '' ],
	'right_n1': [ 'right', 3, 1, 1, 0.6, [ null ], '' ]
};


// FUNCTIONS //

/**
* Parses a JSONL fixture line.
*
* @private
* @param {string} line - JSON line text
* @returns {Object} parsed fixture entry
*/
function parseLine( line ) {
	return JSON.parse( line );
}

/**
* Returns a fixture case by name.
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
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let relErr, i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) );
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

/**
* Builds the M-by-N matrix of the Fortran test, `C(i,j) = mod(3i+7j, 11) - 5` (1-based), in column-major order with leading dimension M.
*
* @private
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - columns
* @param {string} zero - `'cols'` zeros the last two columns, `'rows'` the last row
* @returns {Float64Array} matrix
*/
function matrix( M, N, zero ) {
	const C = new Float64Array( M * N );
	let i, j;
	for ( j = 1; j <= N; j++ ) {
		for ( i = 1; i <= M; i++ ) {
			C[ ( i - 1 ) + ( ( j - 1 ) * M ) ] = ( ( ( 3 * i ) + ( 7 * j ) ) % 11 ) - 5;
		}
	}
	for ( i = 0; i < M; i++ ) {
		if ( zero === 'cols' ) {
			C[ i + ( ( N - 1 ) * M ) ] = 0.0;
			C[ i + ( ( N - 2 ) * M ) ] = 0.0;
		}
		if ( zero === 'rows' ) {
			C[ ( M - 1 ) + ( i * M ) ] = 0.0;
		}
	}
	return C;
}

/**
* Copies the reflector of a case into storage with a given stride and offset, filling every other slot (the implicit unit element included) with a fill value.
*
* @private
* @param {Array} vl - logical reflector (`null` marks the implicit element)
* @param {integer} stride - stride
* @param {NonNegativeInteger} offset - index of the first logical element
* @param {number} fill - fill value
* @returns {Float64Array} storage
*/
function vector( vl, stride, offset, fill ) {
	const v = new Float64Array( offset + 1 + ( ( vl.length - 1 ) * Math.abs( stride ) ) + 2 ).fill( fill );
	let k;
	for ( k = 0; k < vl.length; k++ ) {
		if ( vl[ k ] !== null ) {
			v[ offset + ( k * stride ) ] = vl[ k ];
		}
	}
	return v;
}

/**
* Runs a fixture case with a given V stride, offset and fill.
*
* @private
* @param {string} name - case name
* @param {integer} sv - stride of V (sign and magnitude)
* @param {number} fill - value in the slots of V that must not be read
* @returns {Object} `{ C, v, v0 }`
*/
function run( name, sv, fill ) {
	const [ side, M, N, , tau, vl, zero ] = CASES[ name ];
	const ov = ( sv < 0 ) ? ( vl.length - 1 ) * -sv : 0;
	const v = vector( vl, sv, ov, fill );
	const v0 = v.slice();
	const C = matrix( M, N, zero );
	const WORK = new Float64Array( Math.max( M, N ) );
	const out = dlarf1f( side, M, N, v, sv, ov, tau, C, 1, Math.max( M, 1 ), 0, WORK, 1, 0 );
	assert.equal( out, C, 'returns C' );
	return {
		'C': C,
		'v': v,
		'v0': v0
	};
}


// TESTS //

test( 'dlarf1f: fixture cases (implicit unit slot holds 999)', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const tc = findCase( name );
		const r = run( name, CASES[ name ][ 3 ], 999.0 );
		assertArrayClose( r.C, tc.C, 1e-14, name + ' C' );
		assert.deepEqual( r.v, r.v0, name + ': v is not written' );
	});
});

test( 'dlarf1f: a NaN in the implicit unit slot is never read', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const tc = findCase( name );
		const r = run( name, CASES[ name ][ 3 ], NaN );
		assertArrayClose( r.C, tc.C, 1e-14, name + ' C' );
	});
});

test( 'dlarf1f: negative strideV addresses the same logical reflector', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const tc = findCase( name );
		const r1 = run( name, -1, NaN );
		const r2 = run( name, -2, NaN );
		assertArrayClose( r1.C, tc.C, 1e-14, name + ' C (strideV=-1)' );
		assertArrayClose( r2.C, tc.C, 1e-14, name + ' C (strideV=-2)' );
	});
});

test( 'dlarf1f: row-major strides and offsets give the same result', function t() {
	const tc = findCase( 'right_3x4' );
	const M = 3;
	const N = 4;
	const Ccol = matrix( M, N, '' );
	const C = new Float64Array( 5 + ( M * N ) ).fill( NaN );
	let i, j;
	for ( i = 0; i < M; i++ ) {
		for ( j = 0; j < N; j++ ) {
			C[ 5 + ( i * N ) + j ] = Ccol[ i + ( j * M ) ];
		}
	}
	const v = new Float64Array( [ NaN, NaN, NaN, 0.4, -0.6, 0.3 ] );
	const WORK = new Float64Array( 2 + M ).fill( NaN );
	dlarf1f( 'right', M, N, v, 1, 2, 0.9, C, N, 1, 5, WORK, 1, 2 );
	for ( i = 0; i < M; i++ ) {
		for ( j = 0; j < N; j++ ) {
			assertArrayClose( [ C[ 5 + ( i * N ) + j ] ], [ tc.C[ i + ( j * M ) ] ], 1e-14, 'C(' + i + ',' + j + ')' );
		}
	}
});

test( 'dlarf1f: matches dlarf with an explicit unit first element', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const [ side, M, N, incv, tau, vl, zero ] = CASES[ name ];
		const r = run( name, incv, NaN );
		const v = vector( vl, incv, 0, 0.0 );
		v[ 0 ] = 1.0;
		const C = matrix( M, N, zero );
		dlarf( side, M, N, v, incv, 0, tau, C, 1, M, 0, new Float64Array( Math.max( M, N ) ), 1, 0 );
		assertArrayClose( r.C, C, 1e-14, name + ' C vs dlarf' );
	});
});

test( 'dlarf1f: M = 0 or N = 0 is a quick return', function t() {
	const v = new Float64Array( [ NaN, 0.5, 0.5 ] );
	let C = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	dlarf1f( 'left', 0, 3, v, 1, 0, 1.5, C, 1, 1, 0, new Float64Array( 3 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( [ 1.0, 2.0, 3.0 ] ) );
	C = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	dlarf1f( 'right', 3, 0, v, 1, 0, 1.5, C, 1, 3, 0, new Float64Array( 3 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( [ 1.0, 2.0, 3.0 ] ) );
	C = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	dlarf1f( 'left', 3, 0, v, 1, 0, 1.5, C, 1, 3, 0, new Float64Array( 1 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( [ 1.0, 2.0, 3.0 ] ) );
});

test( 'dlarf1f: base.js also returns C unchanged for M = 0 or N = 0 (see DIFFERENCES.md)', function t() {
	const v = new Float64Array( [ NaN, 0.5, 0.5 ] );
	let C = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	base( 'left', 0, 3, v, 1, 0, 1.5, C, 1, 1, 1, new Float64Array( 3 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( [ 1.0, 2.0, 3.0 ] ) );
	C = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	base( 'right', 3, 0, v, 1, 0, 1.5, C, 1, 3, 0, new Float64Array( 3 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( [ 1.0, 2.0, 3.0 ] ) );
});

test( 'dlarf1f: a zero C is left unchanged (lastc = 0)', function t() {
	const C = new Float64Array( 6 );
	const v = new Float64Array( [ NaN, 0.5, 0.5 ] );
	dlarf1f( 'left', 3, 2, v, 1, 0, 1.5, C, 1, 3, 0, new Float64Array( 2 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( 6 ) );
});

test( 'dlarf1f: throws on invalid arguments', function t() {
	const v = new Float64Array( 3 );
	const C = new Float64Array( 9 );
	assert.throws( function throws() {
		dlarf1f( 'invalid', 3, 3, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 3 ), 1, 0 );
	}, TypeError );
	assert.throws( function throws() {
		dlarf1f( 'left', -1, 3, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 3 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		dlarf1f( 'left', 3, -1, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 3 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		dlarf1f( 'left', 3, 3, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 3 ), 2, 0 );
	}, RangeError );
	assert.throws( function throws() {
		dlarf1f( 'left', 3, 3, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 2 ), 1, 0 );
	}, RangeError );
});

test( 'dlarf1f: a zero in the implicit unit slot, and zeros past the end of v, are never read', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const tc = findCase( name );
		const r = run( name, CASES[ name ][ 3 ], 0.0 );
		assertArrayClose( r.C, tc.C, 1e-14, name + ' C' );
	});
});

test( 'dlarf1f: rows (left) or columns (right) of C facing trailing zeros of v are never read', function t() {
	[ [ 'left_lastv_trim', [ 3, 4 ] ], [ 'right_lastv_trim', [ 2, 3, 4 ] ] ].forEach( function each( spec ) {
		const [ name, poisoned ] = spec;
		const [ side, M, N, , tau, vl, zero ] = CASES[ name ];
		const tc = findCase( name );
		const C = matrix( M, N, zero );
		let i, j, k, p;
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < M; i++ ) {
				if ( poisoned.indexOf( ( side === 'left' ) ? i : j ) >= 0 ) {
					C[ i + ( j * M ) ] = NaN;
				}
			}
		}
		dlarf1f( side, M, N, vector( vl, 1, 0, NaN ), 1, 0, tau, C, 1, M, 0, new Float64Array( Math.max( M, N ) ), 1, 0 );
		for ( k = 0; k < M * N; k++ ) {
			p = ( side === 'left' ) ? k % M : Math.floor( k / M );
			if ( poisoned.indexOf( p ) >= 0 ) {
				assert.ok( Number.isNaN( C[ k ] ), name + ': poisoned C[' + k + '] stays NaN' );
			} else {
				assertArrayClose( [ C[ k ] ], [ tc.C[ k ] ], 1e-14, name + ' C[' + k + ']' );
			}
		}
	});
});

test( 'dlarf1f: reversing the rows (right) or columns (left) of C reverses those of the result', function t() {
	// H acts on each row of C independently for C*H (each column for H*C), so the reversed input must give the reference result reversed.
	Object.keys( CASES ).forEach( function each( name ) {
		const [ side, M, N, incv, tau, vl, zero ] = CASES[ name ];
		const tc = findCase( name );
		const src = matrix( M, N, zero );
		const C = new Float64Array( M * N );
		let i, j, ii, jj;
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < M; i++ ) {
				ii = ( side === 'right' ) ? M - 1 - i : i;
				jj = ( side === 'left' ) ? N - 1 - j : j;
				C[ ii + ( jj * M ) ] = src[ i + ( j * M ) ];
			}
		}
		dlarf1f( side, M, N, vector( vl, incv, 0, NaN ), incv, 0, tau, C, 1, M, 0, new Float64Array( Math.max( M, N ) ), 1, 0 );
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < M; i++ ) {
				ii = ( side === 'right' ) ? M - 1 - i : i;
				jj = ( side === 'left' ) ? N - 1 - j : j;
				assertArrayClose( [ C[ ii + ( jj * M ) ] ], [ tc.C[ i + ( j * M ) ] ], 1e-14, name + ' C(' + i + ',' + j + ')' );
			}
		}
	});
});
