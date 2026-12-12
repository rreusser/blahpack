/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len */

// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import dlarrv from './../lib/dlarrv.js';


// VARIABLES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dlarrv.jsonl' ), 'utf8' ).trim().split( '\n' );
const fixture = lines.map( function parse( line ) {
	return JSON.parse( line );
});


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
* Subtracts one from each element (1-based fixture indices to 0-based).
*
* @private
* @param {Array} arr - 1-based indices
* @returns {Int32Array} 0-based indices
*/
function zeroBased( arr ) {
	return new Int32Array( arr.map( function sub( v ) {
		return v - 1;
	}));
}

/**
* Runs the layout wrapper on a fixture case and checks every output bit for bit.
*
* @private
* @param {Object} tc - fixture case
* @param {string} order - storage layout of `Z`
* @param {boolean} nullWork - whether to pass `null` workspaces
*/
function check( tc, order, nullWork ) {
	const N = tc.n;
	const M = tc.m;
	const d = new Float64Array( tc.d_in );
	const l = new Float64Array( tc.l_in );
	const w = new Float64Array( tc.w_in );
	const WERR = new Float64Array( tc.werr_in );
	const WGAP = new Float64Array( tc.wgap_in );
	const LDZ = ( order === 'column-major' ) ? N : M;
	const Z = new Float64Array( N * M ).fill( -7.5 );
	const ISUPPZ = new Int32Array( 2 * M ).fill( -100 );
	const WORK = ( nullWork ) ? null : new Float64Array( 12 * N );
	const IWORK = ( nullWork ) ? null : new Int32Array( 7 * N );
	const info = dlarrv( order, N, tc.vl, tc.vu, d, 1, l, 1, tc.pivmin, zeroBased( tc.isplit ), 1, M, tc.dol - 1, tc.dou - 1, 1.0e-3, tc.rtol1, tc.rtol2, w, 1, WERR, 1, WGAP, 1, zeroBased( tc.iblock ), 1, zeroBased( tc.indexw ), 1, new Float64Array( tc.gers ), 1, Z, LDZ, ISUPPZ, 1, WORK, IWORK );
	const z = [];
	let i;
	let j;
	for ( j = 0; j < M; j++ ) {
		for ( i = 0; i < N; i++ ) {
			z.push( ( order === 'column-major' ) ? Z[ i + ( j * LDZ ) ] : Z[ ( i * LDZ ) + j ] );
		}
	}
	assert.equal( info, tc.info, 'info' );
	assert.deepStrictEqual( Array.from( w ), tc.w, 'w' );
	assert.deepStrictEqual( Array.from( WERR ), tc.werr, 'werr' );
	assert.deepStrictEqual( Array.from( WGAP ), tc.wgap, 'wgap' );
	assert.deepStrictEqual( Array.from( d ), tc.d, 'd' );
	assert.deepStrictEqual( Array.from( l ), tc.l, 'l' );
	assert.deepStrictEqual( Array.from( ISUPPZ ), Array.from( zeroBased( tc.isuppz ) ), 'isuppz' );
	assert.deepStrictEqual( z, tc.z, 'z' );
}


// TESTS //

test( 'dlarrv is a function', function t() {
	assert.strictEqual( typeof dlarrv, 'function', 'is a function' );
});

test( 'dlarrv has expected arity', function t() {
	assert.strictEqual( dlarrv.length, 35, 'has expected arity' );
});

test( 'dlarrv throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dlarrv( 'invalid', 2, 0.0, 0.0, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, 1.0e-300, new Int32Array( 2 ), 1, 2, 0, 1, 1.0e-3, 1.0e-8, 1.0e-8, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, new Float64Array( 2 ), 1, new Int32Array( 2 ), 1, new Int32Array( 2 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2, new Int32Array( 4 ), 1, null, null );
	}, TypeError );
});

test( 'dlarrv: column-major, glued Wilkinson matrix', function t() {
	check( findCase( 'glued_wilkinson' ), 'column-major', false );
});

test( 'dlarrv: row-major, split matrix', function t() {
	check( findCase( 'n9_split' ), 'row-major', false );
});

test( 'dlarrv: row-major, eigenvalue subset', function t() {
	check( findCase( 'glued_subset' ), 'row-major', false );
});

test( 'dlarrv: allocates null workspaces', function t() {
	check( findCase( 'n12_index' ), 'column-major', true );
	check( findCase( 'wilkinson21' ), 'row-major', true );
});
