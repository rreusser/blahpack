/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax, max-len, max-statements */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarrv from './../lib/zlarrv.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zlarrv.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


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
* Returns a copy of an array with `1` subtracted from each element.
*
* @private
* @param {Array<integer>} arr - 1-based indices
* @returns {Int32Array} 0-based indices
*/
function minus1( arr ) {
	return new Int32Array( arr.map( function sub( v ) {
		return v - 1;
	}) );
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
	const m = tc.m;
	const ldz = ( order === 'column-major' ) ? n + 1 : m + 2;
	const Z = new Complex128Array( ldz * ( ( order === 'column-major' ) ? m : n ) );
	const Zv = reinterpret( Z, 0 );
	const w = new Float64Array( n );
	const WERR = new Float64Array( n );
	const WGAP = new Float64Array( n );
	const ISUPPZ = new Int32Array( 2 * m ).fill( -1 );
	const d = new Float64Array( tc.d_in );
	const l = new Float64Array( tc.l_in );
	const ISPLIT = new Int32Array( n );
	const IBLOCK = new Int32Array( n );
	const INDEXW = new Int32Array( n );
	let info;
	let iz;
	let i;
	let j;

	for ( i = 0; i < Zv.length; i += 2 ) {
		Zv[ i ] = 99.0;
		Zv[ i + 1 ] = -99.0;
	}
	w.set( tc.w_in );
	WERR.set( tc.werr_in );
	WGAP.set( tc.wgap_in );
	ISPLIT.set( minus1( tc.isplit ) );
	IBLOCK.set( minus1( tc.iblock ) );
	INDEXW.set( minus1( tc.indexw ) );
	info = zlarrv( order, n, tc.vl, tc.vu, d, 1, l, 1, tc.pivmin, ISPLIT, 1, m, tc.dol - 1, tc.dou - 1, 1.0e-3, tc.rtol1, tc.rtol2, w, 1, WERR, 1, WGAP, 1, IBLOCK, 1, INDEXW, 1, new Float64Array( tc.gers ), 1, Z, ldz, ISUPPZ, 1, ( nullWork ) ? null : new Float64Array( 12 * n ), ( nullWork ) ? null : new Int32Array( 7 * n ) );
	assert.equal( info, tc.info, 'info' );
	for ( j = 0; j < m; j++ ) {
		for ( i = 0; i < n; i++ ) {
			iz = ( order === 'column-major' ) ? 2 * ( i + ( j * ldz ) ) : 2 * ( ( i * ldz ) + j );
			assert.ok( Zv[ iz ] === tc.z[ 2 * ( i + ( j * n ) ) ], 'Z(' + i + ',' + j + ')' );
			assert.ok( Zv[ iz + 1 ] === tc.z[ ( 2 * ( i + ( j * n ) ) ) + 1 ], 'Z(' + i + ',' + j + ') imaginary part' );
		}
	}
	assert.deepEqual( Array.from( ISUPPZ ), Array.from( minus1( tc.isuppz ) ), 'ISUPPZ' );
	assert.deepEqual( Array.from( w.subarray( 0, m ) ), tc.w, 'w' );
	assert.deepEqual( Array.from( WERR.subarray( 0, m ) ), tc.werr, 'WERR' );
	assert.deepEqual( Array.from( WGAP.subarray( 0, m ) ), tc.wgap, 'WGAP' );
	assert.deepEqual( Array.from( d ), tc.d, 'd' );
	assert.deepEqual( Array.from( l ), tc.l, 'l' );
}


// TESTS //

test( 'zlarrv is a function', function t() {
	assert.strictEqual( typeof zlarrv, 'function', 'is a function' );
});

test( 'zlarrv has expected arity', function t() {
	assert.strictEqual( zlarrv.length, 35, 'has expected arity' );
});

test( 'zlarrv throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		zlarrv( 'invalid', 1, 0.0, 1.0, new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, 0.0, new Int32Array( 1 ), 1, 1, 0, 0, 1.0e-3, 1e-8, 1e-10, new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, new Int32Array( 1 ), 1, new Int32Array( 1 ), 1, new Float64Array( 2 ), 1, new Complex128Array( 1 ), 1, new Int32Array( 2 ), 1, null, null );
	}, TypeError );
});

test( 'zlarrv throws RangeError for a short workspace', function t() {
	assert.throws( function throws() {
		zlarrv( 'column-major', 1, 0.0, 1.0, new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, 0.0, new Int32Array( 1 ), 1, 1, 0, 0, 1.0e-3, 1e-8, 1e-10, new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, new Int32Array( 1 ), 1, new Int32Array( 1 ), 1, new Float64Array( 2 ), 1, new Complex128Array( 1 ), 1, new Int32Array( 2 ), 1, new Float64Array( 11 ), null );
	}, RangeError );
	assert.throws( function throws() {
		zlarrv( 'column-major', 1, 0.0, 1.0, new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, 0.0, new Int32Array( 1 ), 1, 1, 0, 0, 1.0e-3, 1e-8, 1e-10, new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, new Int32Array( 1 ), 1, new Int32Array( 1 ), 1, new Float64Array( 2 ), 1, new Complex128Array( 1 ), 1, new Int32Array( 2 ), 1, null, new Int32Array( 6 ) );
	}, RangeError );
});

test( 'zlarrv: column-major matches the reference (wilk21, n9_split, glued_w7_dol4_dou9)', function t() {
	check( findCase( 'wilk21' ), 'column-major', false );
	check( findCase( 'n9_split' ), 'column-major', true );
	check( findCase( 'glued_w7_dol4_dou9' ), 'column-major', false );
});

test( 'zlarrv: row-major matches the reference (wilk21, n9_split, glued_w7_dol4_dou9)', function t() {
	check( findCase( 'wilk21' ), 'row-major', true );
	check( findCase( 'n9_split' ), 'row-major', false );
	check( findCase( 'glued_w7_dol4_dou9' ), 'row-major', true );
});
