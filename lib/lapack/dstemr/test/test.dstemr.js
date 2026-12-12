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
import dstemr from './../lib/dstemr.js';


// VARIABLES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const fixture = readFileSync( path.join( fixtureDir, 'dstemr.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	return JSON.parse( line );
});
const JOBZ = {
	'V': 'compute-vectors',
	'N': 'no-vectors'
};
const RANGE = {
	'A': 'all',
	'V': 'value',
	'I': 'index'
};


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
* Runs the layout wrapper on a fixture case and checks the results against it.
*
* @private
* @param {string} name - case name
* @param {string} order - storage layout
* @param {integer} stride - stride of the vectors
* @param {boolean} work - whether to pass workspace arrays (else `null`)
*/
function check( name, order, stride, work ) {
	const tc = findCase( name );
	const N = tc.n;
	const nn = Math.max( N, 1 );
	const as = Math.abs( stride );
	const d = new Float64Array( nn * as );
	const e = new Float64Array( nn * as );
	const w = new Float64Array( nn * as );
	const LDZ = nn + 1;
	const Z = new Float64Array( LDZ * nn );
	const ns = ( tc.range === 'I' ) ? Math.max( 1, tc.iu - tc.il + 1 ) : nn;
	const ISUPPZ = new Int32Array( 2 * ns * as );
	const m = new Int32Array( 1 );
	const tryrac = new Uint8Array( [ tc.tryrac_in ] );
	const od = ( stride < 0 ) ? ( nn - 1 ) * as : 0;
	const oi = ( stride < 0 ) ? ( ( 2 * ns ) - 1 ) * as : 0;
	let i;
	let j;
	for ( i = 0; i < N; i++ ) {
		d[ od + ( i * stride ) ] = tc.d_in[ i ];
		e[ od + ( i * stride ) ] = ( i < N - 1 ) ? tc.e_in[ i ] : 0.0;
	}
	const info = dstemr( order, JOBZ[ tc.jobz ], RANGE[ tc.range ], N, d, stride, e, stride, tc.vl, tc.vu, tc.il - 1, tc.iu - 1, m, w, stride, Z, LDZ, nn, ISUPPZ, stride, tryrac, ( work ) ? new Float64Array( 18 * N ) : null, ( work ) ? new Int32Array( 10 * N ) : null );
	assert.equal( info, tc.info, 'info' );
	assert.equal( m[ 0 ], tc.m, 'm' );
	assert.equal( tryrac[ 0 ], tc.tryrac, 'tryrac' );
	for ( j = 0; j < tc.m; j++ ) {
		assert.equal( w[ od + ( j * stride ) ], tc.w[ j ], 'w' );
		if ( tc.jobz === 'V' ) {
			assert.equal( ISUPPZ[ oi + ( 2 * j * stride ) ], tc.isuppz[ 2 * j ] - 1, 'isuppz' );
			assert.equal( ISUPPZ[ oi + ( ( ( 2 * j ) + 1 ) * stride ) ], tc.isuppz[ ( 2 * j ) + 1 ] - 1, 'isuppz' );
			for ( i = 0; i < N; i++ ) {
				if ( order === 'column-major' ) {
					assert.equal( Z[ i + ( j * LDZ ) ], tc.z[ i + ( j * N ) ], 'z' );
				} else {
					assert.equal( Z[ ( i * LDZ ) + j ], tc.z[ i + ( j * N ) ], 'z' );
				}
			}
		}
	}
}


// TESTS //

test( 'dstemr is a function', function t() {
	assert.strictEqual( typeof dstemr, 'function', 'is a function' );
});

test( 'dstemr has expected arity', function t() {
	assert.strictEqual( dstemr.length, 23, 'has expected arity' );
});

test( 'dstemr: column-major and row-major give the reference results', function t() {
	const names = [ 'n1_all_v', 'n2_all_v', 'n5_value_v', 'n5_index_n', 'split_all_v', 'graded_all_v', 'glued_index_v' ];
	let i;
	for ( i = 0; i < names.length; i++ ) {
		check( names[ i ], 'column-major', 1, true );
		check( names[ i ], 'row-major', 1, true );
		check( names[ i ], 'column-major', -1, false );
		check( names[ i ], 'row-major', 2, false );
	}
});

test( 'dstemr: N = 0', function t() {
	check( 'n0', 'column-major', 1, false );
	check( 'n0', 'row-major', 1, true );
});

test( 'dstemr throws TypeError for an invalid order', function t() {
	assert.throws( function throws() {
		dstemr( 'invalid', 'compute-vectors', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 0.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Float64Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, TypeError );
});

test( 'dstemr throws TypeError for an invalid jobz or range', function t() {
	assert.throws( function throws() {
		dstemr( 'column-major', 'foo', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 0.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Float64Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, TypeError );
	assert.throws( function throws() {
		dstemr( 'column-major', 'compute-vectors', 'foo', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 0.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Float64Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, TypeError );
});

test( 'dstemr throws RangeError for invalid numeric arguments', function t() {
	assert.throws( function throws() {
		dstemr( 'column-major', 'compute-vectors', 'all', -1, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 0.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Float64Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		dstemr( 'column-major', 'compute-vectors', 'value', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 1.0, 0.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Float64Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		dstemr( 'column-major', 'compute-vectors', 'index', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 0.0, -1, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Float64Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		dstemr( 'column-major', 'compute-vectors', 'index', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 0.0, 1, 0, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Float64Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		dstemr( 'column-major', 'compute-vectors', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 0.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Float64Array( 4 ), 1, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		dstemr( 'column-major', 'compute-vectors', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 0.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Float64Array( 4 ), 2, 1, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
});
