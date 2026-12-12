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

import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import dlarre from './../lib/dlarre.js';


// FIXTURES //

const fixtures = readFileSync( resolve( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'dlarre.jsonl' ), 'utf8' )
	.trim()
	.split( '\n' )
	.map( function parse( line ) {
		return JSON.parse( line );
	} );


// FUNCTIONS //

/**
* Returns the fixture with the given name.
*
* @private
* @param {string} name - fixture name
* @returns {Object} fixture
*/
function byName( name ) {
	let i;
	for ( i = 0; i < fixtures.length; i++ ) {
		if ( fixtures[ i ].name === name ) {
			return fixtures[ i ];
		}
	}
	throw new Error( 'missing fixture: ' + name );
}

/**
* Calls the wrapper with arguments of length `N` (and the given range and workspace).
*
* @private
* @param {string} range - range
* @param {integer} N - order
* @param {(Float64Array|null)} WORK - workspace
* @param {(Int32Array|null)} IWORK - integer workspace
* @returns {integer} info
*/
function call( range, N, WORK, IWORK ) {
	const L = Math.max( N, 1 );
	return dlarre( range, N, new Float64Array( 1 ), new Float64Array( 1 ), 0, 0, new Float64Array( L ), 1, new Float64Array( L ), 1, new Float64Array( L ), 1, 1e-8, 1e-8, 1e-16, new Int32Array( 1 ), new Int32Array( L ), 1, new Int32Array( 1 ), new Float64Array( L ), 1, new Float64Array( L ), 1, new Float64Array( L ), 1, new Int32Array( L ), 1, new Int32Array( L ), 1, new Float64Array( 2 * L ), 1, new Float64Array( 1 ), WORK, IWORK );
}


// TESTS //

test( 'dlarre is a function', function t() {
	assert.strictEqual( typeof dlarre, 'function', 'is a function' );
});

test( 'dlarre has the expected arity', function t() {
	assert.strictEqual( dlarre.length, 34, 'arity' );
});

test( 'dlarre throws a TypeError for an invalid range', function t() {
	assert.throws( function throws() {
		call( 'invalid', 2, null, null );
	}, TypeError );
});

test( 'dlarre throws a RangeError for a negative N', function t() {
	assert.throws( function throws() {
		call( 'all', -1, null, null );
	}, RangeError );
});

test( 'dlarre: allocates the workspace when it is null, and matches the reference', function t() {
	const tc = byName( 'wilk11_index_hi' );
	const N = tc.n;
	const d = Float64Array.from( tc.d0.slice( 0, N ) );
	const e = new Float64Array( N );
	const E2 = new Float64Array( N );
	const vl = new Float64Array( [ tc.vl0 ] );
	const vu = new Float64Array( [ tc.vu0 ] );
	const nsplit = new Int32Array( 1 );
	const ISPLIT = new Int32Array( N );
	const m = new Int32Array( 1 );
	const w = new Float64Array( N );
	const WERR = new Float64Array( N );
	const WGAP = new Float64Array( N );
	const IBLOCK = new Int32Array( N );
	const INDEXW = new Int32Array( N );
	const GERS = new Float64Array( 2 * N );
	const pivmin = new Float64Array( 1 );
	let info;
	let k;
	for ( k = 0; k < N - 1; k++ ) {
		e[ k ] = tc.e0[ k ];
		E2[ k ] = e[ k ] * e[ k ];
	}
	info = dlarre( 'index', N, vl, vu, tc.il - 1, tc.iu - 1, d, 1, e, 1, E2, 1, tc.rtol1, tc.rtol2, tc.spltol, nsplit, ISPLIT, 1, m, w, 1, WERR, 1, WGAP, 1, IBLOCK, 1, INDEXW, 1, GERS, 1, pivmin, null, null );
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( m[ 0 ], tc.m, 'm' );
	assert.strictEqual( nsplit[ 0 ], tc.nsplit, 'nsplit' );
	assert.ok( Object.is( vl[ 0 ], tc.vl ), 'vl' );
	assert.ok( Object.is( vu[ 0 ], tc.vu ), 'vu' );
	assert.ok( Object.is( pivmin[ 0 ], tc.pivmin ), 'pivmin' );
	for ( k = 0; k < N; k++ ) {
		assert.ok( Object.is( d[ k ], tc.d[ k ] ), 'd[' + k + ']' );
		assert.ok( Object.is( e[ k ], tc.e[ k ] ), 'e[' + k + ']' );
		assert.ok( Object.is( w[ k ], tc.w[ k ] ), 'w[' + k + ']' );
		assert.ok( Object.is( WERR[ k ], tc.werr[ k ] ), 'werr[' + k + ']' );
		assert.ok( Object.is( WGAP[ k ], tc.wgap[ k ] ), 'wgap[' + k + ']' );
		assert.strictEqual( IBLOCK[ k ], tc.iblock[ k ] - 1, 'iblock[' + k + ']' );
		assert.strictEqual( INDEXW[ k ], tc.indexw[ k ] - 1, 'indexw[' + k + ']' );
	}
});

test( 'dlarre: negative strides address the vectors from their ends', function t() {
	const tc = byName( 'toeplitz_all' );
	const N = tc.n;
	const d = new Float64Array( N );
	const e = new Float64Array( N );
	const E2 = new Float64Array( N );
	const w = new Float64Array( N );
	const m = new Int32Array( 1 );
	const info = ( function run() {
		let k;
		for ( k = 0; k < N; k++ ) {
			d[ N - 1 - k ] = tc.d0[ k ];
		}
		for ( k = 0; k < N - 1; k++ ) {
			e[ N - 1 - k ] = tc.e0[ k ];
			E2[ N - 1 - k ] = tc.e0[ k ] * tc.e0[ k ];
		}
		return dlarre( 'all', N, new Float64Array( 1 ), new Float64Array( 1 ), 0, N - 1, d, -1, e, -1, E2, -1, tc.rtol1, tc.rtol2, tc.spltol, new Int32Array( 1 ), new Int32Array( N ), 1, m, w, -1, new Float64Array( N ), 1, new Float64Array( N ), 1, new Int32Array( N ), 1, new Int32Array( N ), 1, new Float64Array( 2 * N ), 1, new Float64Array( 1 ), new Float64Array( 6 * N ), new Int32Array( 5 * N ) );
	})();
	let k;
	assert.strictEqual( info, 0, 'info' );
	assert.strictEqual( m[ 0 ], N, 'm' );
	for ( k = 0; k < N; k++ ) {
		assert.ok( Object.is( w[ N - 1 - k ], tc.w[ k ] ), 'w[' + k + ']' );
		assert.ok( Object.is( d[ N - 1 - k ], tc.d[ k ] ), 'd[' + k + ']' );
	}
});

test( 'dlarre: N = 0 returns without touching the workspace', function t() {
	assert.strictEqual( call( 'all', 0, null, null ), 0, 'info' );
});
