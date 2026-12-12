/* eslint-disable no-restricted-syntax, max-len, max-statements, max-lines */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import dlar1v from './../lib/strided.js';


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'dlar1v.jsonl' ), 'utf8' ).trim().split( '\n' );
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
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	if ( expected === 0.0 ) {
		assert.ok( Math.abs( actual ) <= tol, msg + ': expected ' + expected + ', got ' + actual );
		return;
	}
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Builds LDL^T factors from a symmetric tridiagonal.
*
* @private
* @param {Array} td - diagonal
* @param {Array} te - sub-diagonal
* @returns {Array} `[ D, L, LD, LLD ]`
*/
function buildLDL( td, te ) {
	let k;

	const n = td.length;
	const D = new Float64Array( n );
	const L = new Float64Array( n );
	const LD = new Float64Array( n );
	const LLD = new Float64Array( n );
	D[ 0 ] = td[ 0 ];
	for ( k = 0; k < n - 1; k += 1 ) {
		L[ k ] = te[ k ] / D[ k ];
		D[ k + 1 ] = td[ k + 1 ] - ( L[ k ] * te[ k ] );
		LD[ k ] = L[ k ] * D[ k ];
		LLD[ k ] = L[ k ] * L[ k ] * D[ k ];
	}
	return [ D, L, LD, LLD ];
}

/**
* Returns the Rayleigh residual `||(T - lambda*I)*z|| / ||z||` on a symmetric tridiagonal.
*
* @private
* @param {Array} td - diagonal
* @param {Array} te - sub-diagonal
* @param {number} lambda - shift
* @param {Float64Array} z - vector
* @param {integer} b1 - start (0-based) index
* @param {integer} bn - end (0-based) index
* @returns {number} residual
*/
function tridiagResid( td, te, lambda, z, b1, bn ) {
	let sum, nz, rr, i;

	sum = 0.0;
	nz = 0.0;
	for ( i = b1 - 1; i <= bn - 1; i += 1 ) {
		rr = ( td[ i ] - lambda ) * z[ i ];
		if ( i > b1 - 1 ) {
			rr += te[ i - 1 ] * z[ i - 1 ];
		}
		if ( i < bn - 1 ) {
			rr += te[ i ] * z[ i + 1 ];
		}
		sum += rr * rr;
		nz += z[ i ] * z[ i ];
	}
	return Math.sqrt( sum / nz );
}

/**
* Invokes `dlar1v` with a fresh output buffer set and returns the outputs.
*
* @private
* @param {Array} factors - LDL factors `[D, L, LD, LLD]`
* @param {integer} n - order
* @param {integer} b1 - start (0-based)
* @param {integer} bn - end (0-based)
* @param {number} lambda - shift
* @param {number} gaptol - tolerance
* @param {boolean} wantnc - compute negcnt
* @param {integer} rin - initial twist (0-based; -1 selects it)
* @returns {Array} outputs `[Z, ISUPPZ, negcnt, ztz, mingma, r, nrminv, resid, rqcorr]`
*/
function runCase( factors, n, b1, bn, lambda, gaptol, wantnc, rin ) {

	const pivmin = 1e-300;
	const Z = new Float64Array( n );
	const WORK = new Float64Array( 4 * n );
	const ISUPPZ = new Int32Array( 2 );
	const negcnt = new Int32Array( 1 );
	const ztz = new Float64Array( 1 );
	const mingma = new Float64Array( 1 );
	const r = new Int32Array( [ rin ] );
	const nrminv = new Float64Array( 1 );
	const resid = new Float64Array( 1 );
	const rqcorr = new Float64Array( 1 );

	dlar1v( n, b1, bn, lambda, factors[ 0 ], 1, 0, factors[ 1 ], 1, 0, factors[ 2 ], 1, 0, factors[ 3 ], 1, 0, pivmin, gaptol, Z, 1, 0, wantnc, negcnt, ztz, mingma, r, ISUPPZ, 1, 0, nrminv, resid, rqcorr, WORK, 1, 0 );

	return [ Z, ISUPPZ, negcnt[ 0 ], ztz[ 0 ], mingma[ 0 ], r[ 0 ], nrminv[ 0 ], resid[ 0 ], rqcorr[ 0 ] ];
}


// TESTS //

test( 'dlar1v strided: tridiag5 smallest eigenvector (Rayleigh residual)', function t() {
	let s, i;

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const lambda = 2.2679491924311229;
	const out = runCase( factors, 5, 0, 4, lambda, 0.0, true, -1 );

	s = 0.0;
	for ( i = 0; i < 5; i += 1 ) {
		s += out[ 0 ][ i ] * out[ 0 ][ i ];
	}
	assertClose( out[ 3 ], s, 1e-13, 'ztz = sum(z^2)' );
	assertClose( out[ 6 ], 1.0 / Math.sqrt( out[ 3 ] ), 1e-13, 'nrminv' );
	assertClose( out[ 7 ], Math.abs( out[ 4 ] ) * out[ 6 ], 1e-13, 'resid' );
	assertClose( out[ 8 ], out[ 4 ] / out[ 3 ], 1e-13, 'rqcorr' );

	const rr = tridiagResid( td, te, lambda, out[ 0 ], 1, 5 );
	assert.ok( rr < 1e-10, 'Rayleigh residual small: ' + rr );

	assert.equal( out[ 1 ][ 0 ], 0, 'isuppz[0] (0-based)' );
	assert.equal( out[ 1 ][ 1 ], 4, 'isuppz[1] (0-based)' );
	assert.ok( out[ 2 ] >= 0, 'negcnt >= 0 when wantnc=true' );
	assert.ok( out[ 5 ] >= 0 && out[ 5 ] <= 4, 'r in range (0-based)' );
});

test( 'dlar1v strided: tridiag5 middle eigenvector (lambda=4)', function t() {

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 4.0, 0.0, true, -1 );

	const rr = tridiagResid( td, te, 4.0, out[ 0 ], 1, 5 );
	assert.ok( rr < 1e-10, 'Rayleigh residual small: ' + rr );
	assert.ok( out[ 3 ] > 0.0, 'ztz > 0' );
	assert.equal( out[ 2 ], 2, 'negcnt = 2' );
});

test( 'dlar1v strided: tridiag3 largest eigenvector', function t() {

	const td = [ 2.0, 3.0, 2.0 ];
	const te = [ 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 3, 0, 2, 4.0, 0.0, true, -1 );

	const rr = tridiagResid( td, te, 4.0, out[ 0 ], 1, 3 );
	assert.ok( rr < 1e-10, 'Rayleigh residual small: ' + rr );
	assert.equal( out[ 2 ], 2, 'negcnt = 2' );
	assert.equal( out[ 1 ][ 0 ], 0, 'isuppz[0] (0-based)' );
	assert.equal( out[ 1 ][ 1 ], 2, 'isuppz[1] (0-based)' );
});

test( 'dlar1v strided: subrange b1=1 bn=3 (0-based), wantnc=false', function t() {

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 1, 3, 3.9, 0.0, false, -1 );

	assert.equal( out[ 0 ][ 0 ], 0.0, 'z[0]=0 outside subrange' );
	assert.equal( out[ 0 ][ 4 ], 0.0, 'z[4]=0 outside subrange' );
	assert.equal( out[ 2 ], -1, 'negcnt = -1 when wantnc=false' );
	assert.ok( out[ 5 ] >= 1 && out[ 5 ] <= 3, 'r in [1,3] (0-based)' );
	assert.equal( out[ 1 ][ 0 ], 1, 'isuppz[0] = b1' );
	assert.equal( out[ 1 ][ 1 ], 3, 'isuppz[1] = bn' );
});

test( 'dlar1v strided: preset twist r=2 (0-based)', function t() {

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 4.0, 0.0, true, 2 );

	assert.equal( out[ 5 ], 2, 'r fixed to input' );
	assert.equal( out[ 0 ][ 2 ], 1.0, 'z[r] = 1 initially' );
	assert.ok( out[ 3 ] >= 1.0, 'ztz >= 1' );

	const rr = tridiagResid( td, te, 4.0, out[ 0 ], 1, 5 );
	assert.ok( rr < 1e-10, 'Rayleigh residual small: ' + rr );
});

test( 'dlar1v strided: nonzero gaptol truncates support', function t() {

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 2.2679491924311229, 1.0e-1, true, -1 );

	assert.ok( out[ 1 ][ 0 ] >= 0, 'isuppz[0] >= 0 (0-based)' );
	assert.ok( out[ 1 ][ 1 ] <= 4, 'isuppz[1] <= 4 (0-based)' );
	assert.ok( out[ 1 ][ 0 ] <= out[ 1 ][ 1 ], 'isuppz sorted' );
	assert.ok( out[ 3 ] > 0, 'ztz > 0' );
});

test( 'dlar1v strided: huge gaptol truncates both sweeps', function t() {

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 4.0, 1.0e9, true, 2 );

	assert.equal( out[ 0 ][ 2 ], 1.0, 'z[2]=1' );
	assert.equal( out[ 0 ][ 1 ], 0.0, 'z[1]=0 (truncated back)' );
	assert.equal( out[ 0 ][ 3 ], 0.0, 'z[3]=0 (truncated forward)' );
	assert.ok( out[ 1 ][ 0 ] > 0, 'isuppz[0] shrunk' );
	assert.ok( out[ 1 ][ 1 ] < 4, 'isuppz[1] shrunk' );
});

test( 'dlar1v strided: ISUPPZ is 0-based (support truncated to the twist row; the reference returns ISUPPZ = 3 3)', function t() {
	const factors = buildLDL( [ 4.0, 4.0, 4.0, 4.0, 4.0 ], [ 1.0, 1.0, 1.0, 1.0 ] );
	const out = runCase( factors, 5, 0, 4, 4.0, 1.0e9, true, 2 );
	assert.equal( out[ 5 ], 2, 'r is 0-based (the reference returns R = 3)' );
	assert.deepEqual( Array.from( out[ 1 ] ), [ 2, 2 ], 'ISUPPZ = [2,2], the 0-based row of the twist' );
});

test( 'dlar1v strided: gaptol truncates mid-sweep on both sides (no NaN), forward sweep and 1/ztz still run', function t() {
	let s3;

	// Eigenvalue 4 - 2*cos(pi/6) of tridiag(1,4,1): z = [1/2, -s3/2, 1, -s3/2, 1/2] with z(3) = 1.
	// With gaptol = 1.5 (|LD| = 1) each sweep keeps one entry and zeroes the next.
	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 2.2679491924311229, 1.5, true, 2 );

	s3 = Math.sqrt( 3.0 ) / 2.0;
	assert.equal( out[ 0 ][ 0 ], 0.0, 'z[0] truncated (backward)' );
	assertClose( out[ 0 ][ 1 ], -s3, 1e-14, 'z[1]' );
	assert.equal( out[ 0 ][ 2 ], 1.0, 'z[2]' );
	assertClose( out[ 0 ][ 3 ], -s3, 1e-14, 'z[3] (forward sweep ran after backward truncation)' );
	assert.equal( out[ 0 ][ 4 ], 0.0, 'z[4] truncated (forward)' );
	assert.equal( out[ 1 ][ 0 ], 1, 'isuppz[0] (0-based)' );
	assert.equal( out[ 1 ][ 1 ], 3, 'isuppz[1] (0-based)' );
	assertClose( out[ 3 ], 2.5, 1e-14, 'ztz' );
	assertClose( out[ 6 ], 1.0 / Math.sqrt( 2.5 ), 1e-14, 'nrminv = 1/sqrt(ztz)' );
	assertClose( out[ 8 ], out[ 4 ] / 2.5, 1e-14, 'rqcorr = mingma/ztz' );
	assertClose( out[ 7 ], Math.abs( out[ 4 ] ) / Math.sqrt( 2.5 ), 1e-14, 'resid' );
});

test( 'dlar1v strided: NaN path with forward truncation still computes nrminv from ztz', function t() {

	// lambda = 4 makes the first pivot of the stationary transform zero (sawnan1).
	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 4.0, 1.0e9, true, 2 );

	assert.equal( out[ 3 ], 1.0, 'ztz = 1 (both sweeps truncated at once)' );
	assert.equal( out[ 6 ], 1.0, 'nrminv = 1/sqrt(ztz)' );
	assert.equal( out[ 8 ], out[ 4 ], 'rqcorr = mingma/ztz' );
	assert.equal( out[ 7 ], Math.abs( out[ 4 ] ), 'resid = |mingma|*nrminv' );
});

test( 'dlar1v strided: b1 != 0 initial WORK seed', function t() {

	const td = [ 5.0, 4.0, 3.0, 4.0, 5.0, 6.0 ];
	const te = [ 1.0, 0.8, 0.9, 0.7, 0.6 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 6, 2, 5, 3.5, 0.0, true, -1 );

	assert.ok( out[ 5 ] >= 2 && out[ 5 ] <= 5, 'r in [2,5] (0-based)' );
	assert.ok( out[ 3 ] > 0, 'ztz > 0' );
	assert.equal( out[ 0 ][ 0 ], 0.0, 'z[0]=0' );
	assert.equal( out[ 0 ][ 1 ], 0.0, 'z[1]=0' );
	assert.equal( out[ 1 ][ 0 ], 2, 'isuppz[0] = b1' );
	assert.equal( out[ 1 ][ 1 ], 5, 'isuppz[1] = bn' );
});

test( 'dlar1v strided: stride support', function t() {
	let i;

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const D2 = new Float64Array( 10 );
	const L2 = new Float64Array( 10 );
	const LD2 = new Float64Array( 10 );
	const LLD2 = new Float64Array( 10 );
	const Z2 = new Float64Array( 10 );
	const WORK = new Float64Array( 4 * 5 );
	const ISUPPZ = new Int32Array( 2 );
	const negcnt = new Int32Array( 1 );
	const ztz = new Float64Array( 1 );
	const mingma = new Float64Array( 1 );
	const r = new Int32Array( [ -1 ] );
	const nrminv = new Float64Array( 1 );
	const resid = new Float64Array( 1 );
	const rqcorr = new Float64Array( 1 );
	for ( i = 0; i < 5; i += 1 ) {
		D2[ 2 * i ] = factors[ 0 ][ i ];
		L2[ 2 * i ] = factors[ 1 ][ i ];
		LD2[ 2 * i ] = factors[ 2 ][ i ];
		LLD2[ 2 * i ] = factors[ 3 ][ i ];
	}
	dlar1v( 5, 0, 4, 4.0, D2, 2, 0, L2, 2, 0, LD2, 2, 0, LLD2, 2, 0, 1e-300, 0.0, Z2, 2, 0, true, negcnt, ztz, mingma, r, ISUPPZ, 1, 0, nrminv, resid, rqcorr, WORK, 1, 0 );

	const z = new Float64Array( 5 );
	for ( i = 0; i < 5; i += 1 ) {
		z[ i ] = Z2[ 2 * i ];
	}
	const rr = tridiagResid( td, te, 4.0, z, 1, 5 );
	assert.ok( rr < 1e-10, 'strided z Rayleigh residual: ' + rr );
	assert.ok( ztz[ 0 ] > 0, 'ztz > 0' );
});

test( 'dlar1v strided: offset support', function t() {
	let i;

	const td = [ 2.0, 3.0, 2.0 ];
	const te = [ 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const D = new Float64Array( 5 );
	const L = new Float64Array( 5 );
	const LD = new Float64Array( 5 );
	const LLD = new Float64Array( 5 );
	const Z = new Float64Array( 5 );
	const WORK = new Float64Array( 4 * 3 );
	const ISUPPZ = new Int32Array( 2 );
	const negcnt = new Int32Array( 1 );
	const ztz = new Float64Array( 1 );
	const mingma = new Float64Array( 1 );
	const r = new Int32Array( [ -1 ] );
	const nrminv = new Float64Array( 1 );
	const resid = new Float64Array( 1 );
	const rqcorr = new Float64Array( 1 );
	for ( i = 0; i < 3; i += 1 ) {
		D[ 2 + i ] = factors[ 0 ][ i ];
		L[ 2 + i ] = factors[ 1 ][ i ];
		LD[ 2 + i ] = factors[ 2 ][ i ];
		LLD[ 2 + i ] = factors[ 3 ][ i ];
	}
	dlar1v( 3, 0, 2, 4.0, D, 1, 2, L, 1, 2, LD, 1, 2, LLD, 1, 2, 1e-300, 0.0, Z, 1, 2, true, negcnt, ztz, mingma, r, ISUPPZ, 1, 0, nrminv, resid, rqcorr, WORK, 1, 0 );

	const z = new Float64Array( 3 );
	for ( i = 0; i < 3; i += 1 ) {
		z[ i ] = Z[ 2 + i ];
	}
	const rr = tridiagResid( td, te, 4.0, z, 1, 3 );
	assert.ok( rr < 1e-10, 'offset z Rayleigh residual: ' + rr );
});

test( 'dlar1v strided: exact fixture match (tridiag3_largest)', function t() {
	let dot, i;

	const tc = findCase( 'tridiag3_largest' );
	const factors = buildLDL( [ 2.0, 3.0, 2.0 ], [ 1.0, 1.0 ] );
	const out = runCase( factors, 3, 0, 2, 4.0, 0.0, true, -1 );
	dot = 0.0;
	for ( i = 0; i < 3; i += 1 ) {
		dot += out[ 0 ][ i ] * tc.z[ i ];
	}
	const sign = ( dot >= 0 ) ? 1.0 : -1.0;
	for ( i = 0; i < 3; i += 1 ) {
		assertClose( sign * out[ 0 ][ i ], tc.z[ i ], 1e-12, 'z[' + i + ']' );
	}
	assertClose( out[ 3 ], tc.ztz, 1e-12, 'ztz' );
	assert.equal( out[ 5 ], tc.r - 1, 'r' );
	assert.equal( out[ 2 ], tc.negcnt, 'negcnt' );
	assert.deepEqual( Array.from( out[ 1 ] ), [ tc.isuppz1 - 1, tc.isuppz2 - 1 ], 'ISUPPZ is 0-based: the reference\'s values minus one' );
});

test( 'dlar1v strided: exact fixture match (tridiag5 cases, T = tridiag(1,4,1))', function t() {
	let factors;
	let msg;
	let tc;
	let c;
	let i;

	// Inputs mirror test/fortran/test_dlar1v.f90: b1/bn/r are 0-based here (the reference's R = 0 maps to -1), and PIVMIN = DLAMCH('S').
	const cases = [
		[ 'tridiag5_smallest', 0, 4, 2.2679491924311229, 0.0, true, -1 ],
		[ 'tridiag5_middle', 0, 4, 4.0, 0.0, true, -1 ],
		[ 'tridiag5_subrange', 1, 3, 3.9, 0.0, false, -1 ],
		[ 'tridiag5_twist3', 0, 4, 4.0, 0.0, true, 2 ],
		[ 'tridiag5_gaptol', 0, 4, 2.2679491924311229, 1.0e-1, true, -1 ]
	];
	const pivmin = 2.2250738585072014e-308;
	for ( c = 0; c < cases.length; c += 1 ) {
		tc = findCase( cases[ c ][ 0 ] );
		factors = buildLDL( [ 4.0, 4.0, 4.0, 4.0, 4.0 ], [ 1.0, 1.0, 1.0, 1.0 ] );
		const Z = new Float64Array( 5 );
		const ISUPPZ = new Int32Array( 2 );
		const negcnt = new Int32Array( 1 );
		const ztz = new Float64Array( 1 );
		const mingma = new Float64Array( 1 );
		const r = new Int32Array( [ cases[ c ][ 6 ] ] );
		const nrminv = new Float64Array( 1 );
		const resid = new Float64Array( 1 );
		const rqcorr = new Float64Array( 1 );
		dlar1v( 5, cases[ c ][ 1 ], cases[ c ][ 2 ], cases[ c ][ 3 ], factors[ 0 ], 1, 0, factors[ 1 ], 1, 0, factors[ 2 ], 1, 0, factors[ 3 ], 1, 0, pivmin, cases[ c ][ 4 ], Z, 1, 0, cases[ c ][ 5 ], negcnt, ztz, mingma, r, ISUPPZ, 1, 0, nrminv, resid, rqcorr, new Float64Array( 20 ), 1, 0 );
		msg = tc.name + ': ';
		for ( i = 0; i < 5; i += 1 ) {
			assertClose( Z[ i ], tc.z[ i ], 1e-14, msg + 'z[' + i + ']' );
		}
		assertClose( ztz[ 0 ], tc.ztz, 1e-14, msg + 'ztz' );
		assert.equal( r[ 0 ], tc.r - 1, msg + 'r (0-based)' );
		if ( tc.mingma !== void 0 ) {
			assertClose( mingma[ 0 ], tc.mingma, 1e-14, msg + 'mingma' );
		}
		if ( tc.negcnt !== void 0 ) {
			assert.equal( negcnt[ 0 ], tc.negcnt, msg + 'negcnt' );
		}
		if ( tc.isuppz1 !== void 0 ) {
			assert.deepEqual( Array.from( ISUPPZ ), [ tc.isuppz1 - 1, tc.isuppz2 - 1 ], msg + 'ISUPPZ (0-based)' );
		}
		if ( tc.nrminv !== void 0 ) {
			assertClose( nrminv[ 0 ], tc.nrminv, 1e-14, msg + 'nrminv' );
			assertClose( resid[ 0 ], tc.resid, 1e-14, msg + 'resid' );
			assertClose( rqcorr[ 0 ], tc.rqcorr, 1e-14, msg + 'rqcorr' );
		}
	}
});


// VALIDATION TESTS //

const ORDINALS = [ 'First', 'Second', 'Third', 'Fourth', 'Fifth', 'Sixth', 'Seventh', 'Eighth', 'Ninth', 'Tenth', '11th', '12th', '13th', '14th', '15th', '16th', '17th', '18th', '19th', '20th', '21st', '22nd', '23rd', '24th', '25th', '26th', '27th', '28th', '29th', '30th', '31st', '32nd', '33rd', '34th', '35th' ];

/**
* Returns a valid argument list for a 3x3 problem (diagonal `D = [2,2,2]`, `L = 0`).
*
* @private
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} lwork - length of `WORK`
* @returns {Array} arguments
*/
function validArgs( N, lwork ) {
	const D = new Float64Array( [ 2.0, 2.0, 2.0 ] );
	const L = new Float64Array( 3 );
	return [ N, 0, N - 1, 1.0, D, 1, 0, L, 1, 0, new Float64Array( 3 ), 1, 0, new Float64Array( 3 ), 1, 0, 1e-300, 0.0, new Float64Array( N ), 1, 0, true, new Int32Array( 1 ), new Float64Array( 1 ), new Float64Array( 1 ), new Int32Array( [ -1 ] ), new Int32Array( 2 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( lwork ), 1, 0 ]; // eslint-disable-line max-len
}

test( 'dlar1v strided: valid arguments return ISUPPZ', function t() {
	const args = validArgs( 3, 12 );
	const out = dlar1v.apply( null, args );
	assert.equal( out, args[ 26 ], 'returns ISUPPZ' );
	assert.ok( args[ 26 ][ 0 ] >= 0 && args[ 26 ][ 1 ] <= 2, 'support within [b1, bn]' );
	assert.equal( args[ 23 ][ 0 ] > 0, true, 'ztz > 0' );
});

test( 'dlar1v strided: throws a TypeError naming each argument of the wrong type', function t() {
	let args;
	let i;
	for ( i = 0; i < ORDINALS.length; i++ ) {
		args = validArgs( 3, 12 );
		args[ i ] = 'beep';
		assert.throws( function throws() {
			dlar1v.apply( null, args );
		}, {
			'name': 'TypeError',
			'message': new RegExp( '^invalid argument\\. ' + ORDINALS[ i ] + ' argument must be ' )
		}, 'argument ' + ( i + 1 ) );
	}
});

test( 'dlar1v strided: throws a RangeError if WORK is too short or strideWork is not 1', function t() {
	let args = validArgs( 3, 11 );
	assert.throws( function throws() {
		dlar1v.apply( null, args );
	}, RangeError );
	args = validArgs( 3, 13 );
	args[ 34 ] = 2;
	assert.throws( function throws() {
		dlar1v.apply( null, args );
	}, RangeError );
	args = validArgs( 3, 24 );
	args[ 33 ] = 2;
	assert.throws( function throws() {
		dlar1v.apply( null, args );
	}, /strideWork/ );
});
