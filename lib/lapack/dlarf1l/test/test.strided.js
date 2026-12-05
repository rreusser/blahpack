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
import dlarf1l from './../lib/strided.js';
import base from './../lib/base.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const raw = readFileSync( path.join( fixtureDir, 'dlarf1l.jsonl' ), 'utf8' );
const lines = raw.trim().split( '\n' );
const fixture = lines.map( parseLine );

// Inputs of each fixture case (test/fortran/test_dlarf1l.f90). `null` is the implicit unit element, which holds 999 in storage.
const CASES = {
	'left_4x3': [ 'left', 4, 3, 1, 1.2, [ 0.5, -0.25, 0.75, null ], '' ],
	'right_3x4': [ 'right', 3, 4, 1, 0.9, [ 0.4, -0.6, 0.3, null ], '' ],
	'left_incv2': [ 'left', 4, 3, 2, 1.2, [ 0.5, -0.25, 0.75, null ], '' ],
	'right_incv3': [ 'right', 3, 4, 3, 0.9, [ 0.4, -0.6, 0.3, null ], '' ],
	'tau_zero': [ 'left', 3, 3, 1, 0.0, [ 0.5, 0.25, null ], '' ],
	'left_firstv_trim': [ 'left', 5, 3, 1, 1.1, [ 0.0, 0.0, 0.5, -0.7, null ], '' ],
	'right_firstv_trim': [ 'right', 3, 5, 1, 1.3, [ 0.0, 0.0, 0.0, -0.5, null ], '' ],
	'left_firstv_eq_lastv': [ 'left', 4, 3, 1, 1.7, [ 0.0, 0.0, 0.0, null ], '' ],
	'left_lastc_trim': [ 'left', 4, 4, 1, 1.2, [ 0.5, -0.25, 0.75, null ], 'cols' ],
	'right_lastc_trim': [ 'right', 4, 4, 1, 0.8, [ 0.5, -0.25, 0.75, null ], 'rows' ],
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
	const out = dlarf1l( side, M, N, v, sv, ov, tau, C, 1, Math.max( M, 1 ), 0, WORK, 1, 0 );
	assert.equal( out, C, 'returns C' );
	return {
		'C': C,
		'v': v,
		'v0': v0
	};
}


// TESTS //

test( 'dlarf1l: fixture cases (implicit unit slot holds 999)', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const tc = findCase( name );
		const r = run( name, CASES[ name ][ 3 ], 999.0 );
		assertArrayClose( r.C, tc.C, 1e-14, name + ' C' );
		assert.deepEqual( r.v, r.v0, name + ': v is not written' );
	});
});

test( 'dlarf1l: a NaN in the implicit unit slot is never read', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const tc = findCase( name );
		const r = run( name, CASES[ name ][ 3 ], NaN );
		assertArrayClose( r.C, tc.C, 1e-14, name + ' C' );
	});
});

test( 'dlarf1l: negative strideV addresses the same logical reflector', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const tc = findCase( name );
		const r1 = run( name, -1, NaN );
		const r2 = run( name, -2, NaN );
		assertArrayClose( r1.C, tc.C, 1e-14, name + ' C (strideV=-1)' );
		assertArrayClose( r2.C, tc.C, 1e-14, name + ' C (strideV=-2)' );
	});
});

test( 'dlarf1l: row-major strides and offsets give the same result', function t() {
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
	const v = new Float64Array( [ NaN, NaN, 0.4, -0.6, 0.3, NaN ] );
	const WORK = new Float64Array( 2 + M ).fill( NaN );
	dlarf1l( 'right', M, N, v, 1, 2, 0.9, C, N, 1, 5, WORK, 1, 2 );
	for ( i = 0; i < M; i++ ) {
		for ( j = 0; j < N; j++ ) {
			assertArrayClose( [ C[ 5 + ( i * N ) + j ] ], [ tc.C[ i + ( j * M ) ] ], 1e-14, 'C(' + i + ',' + j + ')' );
		}
	}
});

test( 'dlarf1l: matches dlarf with an explicit unit last element', function t() {
	Object.keys( CASES ).forEach( function each( name ) {
		const [ side, M, N, incv, tau, vl, zero ] = CASES[ name ];
		const r = run( name, incv, NaN );
		const v = vector( vl, incv, 0, 0.0 );
		v[ ( vl.length - 1 ) * incv ] = 1.0;
		const C = matrix( M, N, zero );
		dlarf( side, M, N, v, incv, 0, tau, C, 1, M, 0, new Float64Array( Math.max( M, N ) ), 1, 0 );
		assertArrayClose( r.C, C, 1e-14, name + ' C vs dlarf' );
	});
});

test( 'dlarf1l: right side with v(1:N-1) = 0 scales column N (the reference scales column 1; see DIFFERENCES.md)', function t() {
	const M = 3;
	const N = 4;
	const tau = 1.7;
	const C = matrix( M, N, '' );
	const expected = matrix( M, N, '' );
	let i;
	for ( i = 0; i < M; i++ ) {
		expected[ i + ( ( N - 1 ) * M ) ] *= 1.0 - tau;
	}
	dlarf1l( 'right', M, N, new Float64Array( [ 0.0, 0.0, 0.0, NaN ] ), 1, 0, tau, C, 1, M, 0, new Float64Array( M ), 1, 0 );
	assertArrayClose( C, expected, 1e-15, 'C' );

	// The same result as dlarf with v = e(N):
	const C2 = matrix( M, N, '' );
	dlarf( 'right', M, N, new Float64Array( [ 0.0, 0.0, 0.0, 1.0 ] ), 1, 0, tau, C2, 1, M, 0, new Float64Array( M ), 1, 0 );
	assertArrayClose( C, C2, 1e-15, 'C vs dlarf' );
});

test( 'dlarf1l: M = 0 or N = 0 is a quick return', function t() {
	const v = new Float64Array( [ 0.5, 0.5, NaN ] );
	let C = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	dlarf1l( 'left', 0, 3, v, 1, 0, 1.5, C, 1, 1, 0, new Float64Array( 3 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( [ 1.0, 2.0, 3.0 ] ) );
	C = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	dlarf1l( 'right', 3, 0, v, 1, 0, 1.5, C, 1, 3, 0, new Float64Array( 3 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( [ 1.0, 2.0, 3.0 ] ) );
	C = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	dlarf1l( 'left', 3, 0, v, 1, 0, 1.5, C, 1, 3, 0, new Float64Array( 1 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( [ 1.0, 2.0, 3.0 ] ) );
});

test( 'dlarf1l: a zero C is left unchanged (lastc = 0)', function t() {
	const C = new Float64Array( 6 );
	const v = new Float64Array( [ 0.5, 0.5, NaN ] );
	dlarf1l( 'left', 3, 2, v, 1, 0, 1.5, C, 1, 3, 0, new Float64Array( 2 ), 1, 0 );
	assert.deepEqual( C, new Float64Array( 6 ) );
});

test( 'dlarf1l: throws on invalid arguments', function t() {
	const v = new Float64Array( 3 );
	const C = new Float64Array( 9 );
	assert.throws( function throws() {
		dlarf1l( 'invalid', 3, 3, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 3 ), 1, 0 );
	}, TypeError );
	assert.throws( function throws() {
		dlarf1l( 'left', -1, 3, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 3 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		dlarf1l( 'left', 3, -1, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 3 ), 1, 0 );
	}, RangeError );
	assert.throws( function throws() {
		dlarf1l( 'left', 3, 3, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 3 ), 2, 0 );
	}, RangeError );
	assert.throws( function throws() {
		dlarf1l( 'left', 3, 3, v, 1, 0, 1.0, C, 1, 3, 0, new Float64Array( 2 ), 1, 0 );
	}, RangeError );
});

test( 'dlarf1l: v(1:lastv-1) = 0 with a zero in the unit slot scales row lastv by 1 - tau exactly (Inf stays Inf)', function t() {
	// H = I - tau*e(3)*e(3)^T, so H*C scales row 3 by 1 - tau = -0.5 and leaves the other rows alone. The scan must stop at the unit slot (it holds 0 here, as do the slots past it): a scale by 1 - tau maps Inf to -Inf, while C - tau*C would give NaN.
	const v = new Float64Array( 5 );
	const C = new Float64Array( [ 1.0, 2.0, Infinity, 3.0, 4.0, -Infinity ] );
	dlarf1l( 'left', 3, 2, v, 1, 0, 1.5, C, 1, 3, 0, new Float64Array( 2 ), 1, 0 );
	assert.deepStrictEqual( Array.from( C ), [ 1.0, 2.0, -Infinity, 3.0, 4.0, Infinity ] );
});

test( 'dlarf1l: base with M = 0 (left) leaves C and the memory around it unchanged', function t() {
	const v = new Float64Array( [ 0.5, 0.5 ] );
	const C = new Float64Array( [ 7.0, 1.0, 2.0, 3.0 ] );
	base( 'left', 0, 2, v, 1, 0, 1.5, C, 1, 1, 1, new Float64Array( 2 ), 1, 0 );
	assert.deepStrictEqual( Array.from( C ), [ 7.0, 1.0, 2.0, 3.0 ] );
});
