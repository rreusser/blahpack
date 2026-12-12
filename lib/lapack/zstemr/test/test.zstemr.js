/* eslint-disable no-restricted-syntax, max-len */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zstemr from './../lib/zstemr.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zstemr.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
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
* Returns a test case from the fixture data.
*
* @private
* @param {string} name - test case name
* @returns {Object} test case
*/
function findCase( name ) {
	return fixture.find( function find( t ) {
		return t.name === name;
	});
}

/**
* Runs the layout wrapper on a fixture case and checks every output against it.
*
* @private
* @param {Object} tc - fixture case
* @param {string} order - storage layout
* @param {boolean} nullWork - whether to pass `null` workspaces
*/
function check( tc, order, nullWork ) {
	const n = tc.n;
	const ncols = Math.max( 1, n );
	const ldz = ( order === 'column-major' ) ? n + 1 : ncols + 2;
	const Z = new Complex128Array( ldz * ( ( order === 'column-major' ) ? ncols : n ) );
	const Zv = reinterpret( Z, 0 );
	const w = new Float64Array( n );
	const ISUPPZ = new Int32Array( 2 * ncols ).fill( -9 );
	const d = new Float64Array( tc.d_in );
	const e = new Float64Array( tc.e_in );
	const m = new Int32Array( 1 );
	const tryrac = new Uint8Array( [ tc.tryrac_in ] );
	const lw = ( tc.jobz === 'V' ) ? 18 * n : 12 * n;
	const liw = ( tc.jobz === 'V' ) ? 10 * n : 8 * n;
	let info;
	let iz;
	let i;
	let j;

	e[ n - 1 ] = 0.0;
	info = zstemr( order, JOBZ[ tc.jobz ], RANGE[ tc.range ], n, d, 1, e, 1, tc.vl, tc.vu, tc.il - 1, tc.iu - 1, m, w, 1, Z, ldz, tc.nzc, ISUPPZ, 1, tryrac, ( nullWork ) ? null : new Float64Array( lw ), ( nullWork ) ? null : new Int32Array( liw ) );
	assert.equal( info, tc.info, 'info' );
	assert.equal( m[ 0 ], tc.m, 'm' );
	assert.equal( tryrac[ 0 ], tc.tryrac, 'tryrac' );
	assert.deepEqual( Array.from( w.subarray( 0, tc.m ) ), tc.w || [], 'w' );
	if ( tc.z ) {
		for ( j = 0; j < tc.m; j++ ) {
			for ( i = 0; i < n; i++ ) {
				iz = ( order === 'column-major' ) ? 2 * ( i + ( j * ldz ) ) : 2 * ( ( i * ldz ) + j );
				assert.ok( Zv[ iz ] === tc.z[ 2 * ( i + ( j * n ) ) ], 'Z(' + i + ',' + j + ')' );
				assert.ok( Zv[ iz + 1 ] === tc.z[ ( 2 * ( i + ( j * n ) ) ) + 1 ], 'Z(' + i + ',' + j + ') imaginary part' );
			}
		}
		assert.deepEqual( Array.from( ISUPPZ.subarray( 0, 2 * tc.m ) ), tc.isuppz.map( function sub( v ) {
			return v - 1;
		}), 'ISUPPZ' );
	}
	assert.deepEqual( Array.from( d ), tc.d, 'd' );
	assert.deepEqual( Array.from( e ), tc.e, 'e' );
}


// TESTS //

test( 'zstemr is a function', function t() {
	assert.strictEqual( typeof zstemr, 'function', 'is a function' );
});

test( 'zstemr has expected arity', function t() {
	assert.strictEqual( zstemr.length, 23, 'has expected arity' );
});

test( 'zstemr throws TypeError for an invalid order', function t() {
	assert.throws( function throws() {
		zstemr( 'invalid', 'compute-vectors', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, TypeError );
});

test( 'zstemr throws for invalid arguments', function t() {
	assert.throws( function throws() {
		zstemr( 'column-major', 'invalid', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, TypeError );
	assert.throws( function throws() {
		zstemr( 'column-major', 'compute-vectors', 'invalid', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, TypeError );
	assert.throws( function throws() {
		zstemr( 'column-major', 'compute-vectors', 'all', -1, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'column-major', 'compute-vectors', 'value', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 1.0, 0.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'column-major', 'compute-vectors', 'index', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, -1, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'column-major', 'compute-vectors', 'index', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, 1, 0, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'column-major', 'compute-vectors', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 1, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'column-major', 'no-vectors', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 0, 0, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'column-major', 'compute-vectors', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 2, 1, new Int32Array( 4 ), 1, new Uint8Array( 1 ), null, null );
	}, RangeError );
	assert.throws( function throws() {
		zstemr( 'column-major', 'compute-vectors', 'all', 2, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 0.0, 1.0, 0, 1, new Int32Array( 1 ), new Float64Array( 2 ), 1, new Complex128Array( 4 ), 2, 2, new Int32Array( 4 ), 1, new Uint8Array( 1 ), new Float64Array( 35 ), null );
	}, RangeError );
});

test( 'zstemr: column-major matches the reference', function t() {
	check( findCase( 'n2_swap_v_a' ), 'column-major', false );
	check( findCase( 'n6_v_v' ), 'column-major', true );
	check( findCase( 'n9_split_v_a' ), 'column-major', false );
	check( findCase( 'n9_split_n_i' ), 'column-major', true );
	check( findCase( 'wilk21p3_v_a' ), 'column-major', true );
});

test( 'zstemr: row-major matches the reference', function t() {
	check( findCase( 'n2_swap_v_a' ), 'row-major', true );
	check( findCase( 'n6_v_v' ), 'row-major', false );
	check( findCase( 'n9_split_v_a' ), 'row-major', true );
	check( findCase( 'n9_split_n_i' ), 'row-major', false );
	check( findCase( 'glued_w7_v_a' ), 'row-major', true );
});

test( 'zstemr: negative strides', function t() {
	const tc = findCase( 'n6_n_a' );
	const n = tc.n;
	const d = new Float64Array( tc.d_in ).reverse();
	const e = new Float64Array( tc.e_in );
	const w = new Float64Array( n );
	const m = new Int32Array( 1 );
	let info;
	e[ n - 1 ] = 0.0;
	e.reverse();
	info = zstemr( 'column-major', 'no-vectors', 'all', n, d, -1, e, -1, 0.0, 0.0, 0, 0, m, w, -1, new Complex128Array( 1 ), 1, 0, new Int32Array( 2 ), -1, new Uint8Array( [ 1 ] ), null, null );
	assert.equal( info, 0, 'info' );
	assert.equal( m[ 0 ], n, 'm' );
	assert.deepEqual( Array.from( w ).reverse(), tc.w, 'w' );
});
