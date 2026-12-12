/* eslint-disable no-restricted-syntax, max-len, max-statements, max-lines */

// MODULES //

import test from 'node:test';
import { readFileSync } from 'node:fs';
import path from 'node:path';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlar1v from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';
import zlar1v_signed_zeros from './fixtures/zlar1v_signed_zeros.json' with { type: 'json' };
import zlar1v_signed_zeros_middle from './fixtures/zlar1v_signed_zeros_middle.json' with { type: 'json' };
import zlar1v_signed_zeros_nan_path from './fixtures/zlar1v_signed_zeros_nan_path.json' with { type: 'json' };
import zlar1v_nan_path_zero_backward from './fixtures/zlar1v_nan_path_zero_backward.json' with { type: 'json' };
import zlar1v_nan_path_zero_forward from './fixtures/zlar1v_nan_path_zero_forward.json' with { type: 'json' };
import zlar1v_nan_path_ld_zero_gaptol0 from './fixtures/zlar1v_nan_path_ld_zero_gaptol0.json' with { type: 'json' };
import zlar1v_nan_path_ld_zero_gaptol_tiny from './fixtures/zlar1v_nan_path_ld_zero_gaptol_tiny.json' with { type: 'json' };


// FIXTURES //

const fixtureDir = path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures' );
const lines = readFileSync( path.join( fixtureDir, 'zlar1v.jsonl' ), 'utf8' ).trim().split( '\n' );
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
* Asserts approximate equality.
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
* @returns {Array} `[D, L, LD, LLD]`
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
* Computes the Rayleigh residual for a real-valued vector stored in a reinterpreted complex view.
*
* @private
* @param {Array} td - diagonal
* @param {Array} te - sub-diagonal
* @param {number} lambda - shift
* @param {Float64Array} zr - real view of the complex eigenvector (re/im interleaved)
* @param {integer} b1 - start (0-based)
* @param {integer} bn - end (0-based)
* @returns {number} residual
*/
function tridiagResid( td, te, lambda, zr, b1, bn ) {
	let sum, nz, rr, zi, i;

	sum = 0.0;
	nz = 0.0;
	for ( i = b1 - 1; i <= bn - 1; i += 1 ) {
		zi = zr[ 2 * i ];
		rr = ( td[ i ] - lambda ) * zi;
		if ( i > b1 - 1 ) {
			rr += te[ i - 1 ] * zr[ 2 * ( i - 1 ) ];
		}
		if ( i < bn - 1 ) {
			rr += te[ i ] * zr[ 2 * ( i + 1 ) ];
		}
		sum += rr * rr;
		nz += zi * zi;
	}
	return Math.sqrt( sum / nz );
}

/**
* Invokes `zlar1v` with a fresh output buffer set and returns the outputs.
*
* @private
* @param {Array} factors - LDL factors
* @param {integer} n - order
* @param {integer} b1 - start (0-based)
* @param {integer} bn - end (0-based)
* @param {number} lambda - shift
* @param {number} gaptol - tolerance
* @param {boolean} wantnc - compute negcnt
* @param {integer} rin - initial twist (0-based; -1 selects it)
* @param {number} [zfill=0] - value every part of `Z` holds on entry
* @returns {Array} outputs `[Zv, ISUPPZ, negcnt, ztz, mingma, r, nrminv, resid, rqcorr]`
*/
function runCase( factors, n, b1, bn, lambda, gaptol, wantnc, rin, zfill ) {

	const pivmin = 1e-300;
	const Z = new Complex128Array( n );
	const Zv = reinterpret( Z, 0 );
	Zv.fill( zfill || 0.0 );
	const WORK = new Float64Array( 4 * n );
	const ISUPPZ = new Int32Array( 2 );
	const negcnt = new Int32Array( 1 );
	const ztz = new Float64Array( 1 );
	const mingma = new Float64Array( 1 );
	const r = new Int32Array( [ rin ] );
	const nrminv = new Float64Array( 1 );
	const resid = new Float64Array( 1 );
	const rqcorr = new Float64Array( 1 );

	zlar1v( n, b1, bn, lambda, factors[ 0 ], 1, 0, factors[ 1 ], 1, 0, factors[ 2 ], 1, 0, factors[ 3 ], 1, 0, pivmin, gaptol, Z, 1, 0, wantnc, negcnt, ztz, mingma, r, ISUPPZ, 1, 0, nrminv, resid, rqcorr, WORK, 1, 0 );

	return [ Zv, ISUPPZ, negcnt[ 0 ], ztz[ 0 ], mingma[ 0 ], r[ 0 ], nrminv[ 0 ], resid[ 0 ], rqcorr[ 0 ] ];
}


// TESTS //

test( 'zlar1v strided: tridiag5 smallest eigenvector (Rayleigh residual)', function t() {
	let s, i;

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const lambda = 2.2679491924311229;
	const out = runCase( factors, 5, 0, 4, lambda, 0.0, true, -1 );

	for ( i = 0; i < 5; i += 1 ) {
		assert.ok( out[ 0 ][ ( 2 * i ) + 1 ] === 0.0, 'im(z[' + i + ']) = 0' ); // a signed zero, as in the reference
	}

	s = 0.0;
	for ( i = 0; i < 5; i += 1 ) {
		s += out[ 0 ][ 2 * i ] * out[ 0 ][ 2 * i ];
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
});

test( 'zlar1v strided: tridiag5 middle eigenvector (lambda=4)', function t() {

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 4.0, 0.0, true, -1 );

	const rr = tridiagResid( td, te, 4.0, out[ 0 ], 1, 5 );
	assert.ok( rr < 1e-10, 'Rayleigh residual small: ' + rr );
	assert.ok( out[ 3 ] > 0.0, 'ztz > 0' );
	assert.equal( out[ 2 ], 2, 'negcnt = 2' );
});

test( 'zlar1v strided: matches the reference on signed zeros, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	let out = runCase( factors, 5, 0, 4, 2.2679491924311229, 0.0, true, -1 );
	assertReference( out[ 0 ], zlar1v_signed_zeros.z, 'z' );
	assert.equal( out[ 5 ], zlar1v_signed_zeros.r - 1, 'r' );

	out = runCase( factors, 5, 0, 4, 4.0, 0.0, true, -1 );
	assertReference( out[ 0 ], zlar1v_signed_zeros_middle.z, 'z' );
	assert.equal( out[ 5 ], zlar1v_signed_zeros_middle.r - 1, 'r' );

	// NaN path: lambda = 4 makes a pivot zero (sawnan); the twist is preset at r = 3
	out = runCase( factors, 5, 0, 4, 4.0, 0.0, true, 2 );
	assertReference( out[ 0 ], zlar1v_signed_zeros_nan_path.z, 'z (NaN path)' );
	assert.equal( out[ 5 ], zlar1v_signed_zeros_nan_path.r - 1, 'r (NaN path)' );
	assertReference( new Float64Array( [ out[ 3 ] ] ), zlar1v_signed_zeros_nan_path.ztz, 'ztz (NaN path)' );
});

test( 'zlar1v strided: NaN path, an entry that underflows to zero sends the next through Z = -( ( LD/LD )*Z ) (reference, bit for bit in the reference-exact mode)', function t() {
	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0 ];
	let factors = buildLDL( td, [ 1.0, 3.0e-200, 2.0e-200, 1.0e-200, 1.0, 1.0 ] );
	let out = runCase( factors, 7, 0, 6, 4.0, 0.0, true, 4, 0.25 );
	assertReference( out[ 0 ], zlar1v_nan_path_zero_backward.z, 'z (backward)' );
	assert.equal( out[ 5 ], zlar1v_nan_path_zero_backward.r - 1, 'r (backward)' );
	assertReference( new Float64Array( [ out[ 3 ] ] ), zlar1v_nan_path_zero_backward.ztz, 'ztz (backward)' );

	factors = buildLDL( td, [ 1.0, 1.0, 1.0e-200, 2.0e-200, 3.0e-200, 1.0 ] );
	out = runCase( factors, 7, 0, 6, 4.0, 0.0, true, 2, 0.25 );
	assertReference( out[ 0 ], zlar1v_nan_path_zero_forward.z, 'z (forward)' );
	assert.equal( out[ 5 ], zlar1v_nan_path_zero_forward.r - 1, 'r (forward)' );
	assertReference( new Float64Array( [ out[ 3 ] ] ), zlar1v_nan_path_zero_forward.ztz, 'ztz (forward)' );
});

test( 'zlar1v strided: NaN path with LD(2) = LD(5) = 0, gaptol = 0 keeps going and gaptol = 1e-300 truncates (reference; ISUPPZ 0-based, the reference minus one; bit for bit in the reference-exact mode)', function t() {
	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const factors = buildLDL( td, [ 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 ] );
	let tc = zlar1v_nan_path_ld_zero_gaptol0;
	let out = runCase( factors, 7, 0, 6, 4.0, 0.0, true, 3, 0.25 );
	assertReference( out[ 0 ], tc.z, 'z (gaptol = 0)' );
	assert.equal( out[ 5 ], tc.r - 1, 'r (gaptol = 0)' );
	assert.deepEqual( Array.from( out[ 1 ] ), [ tc.isuppz1 - 1, tc.isuppz2 - 1 ], 'isuppz, 0-based (gaptol = 0)' );

	tc = zlar1v_nan_path_ld_zero_gaptol_tiny;
	out = runCase( factors, 7, 0, 6, 4.0, 1.0e-300, true, 3, 0.25 );
	assertReference( out[ 0 ], tc.z, 'z (gaptol = 1e-300)' );
	assert.equal( out[ 5 ], tc.r - 1, 'r (gaptol = 1e-300)' );
	assert.deepEqual( Array.from( out[ 1 ] ), [ tc.isuppz1 - 1, tc.isuppz2 - 1 ], 'isuppz, 0-based (gaptol = 1e-300)' );
});

test( 'zlar1v strided: tridiag3 largest eigenvector (fixture match up to sign)', function t() {
	let dot, i;

	const tc = findCase( 'tridiag3_largest' );
	const factors = buildLDL( [ 2.0, 3.0, 2.0 ], [ 1.0, 1.0 ] );
	const out = runCase( factors, 3, 0, 2, 4.0, 0.0, true, -1 );
	dot = 0.0;
	for ( i = 0; i < 3; i += 1 ) {
		dot += out[ 0 ][ 2 * i ] * tc.z[ 2 * i ];
	}
	const sign = ( dot >= 0 ) ? 1.0 : -1.0;
	for ( i = 0; i < 3; i += 1 ) {
		assertClose( sign * out[ 0 ][ 2 * i ], tc.z[ 2 * i ], 1e-12, 're(z[' + i + '])' );
		assert.ok( out[ 0 ][ ( 2 * i ) + 1 ] === 0.0, 'im(z[' + i + ']) = 0' ); // a signed zero, as in the reference
	}
	assertClose( out[ 3 ], tc.ztz, 1e-12, 'ztz' );
	assert.equal( out[ 5 ], tc.r - 1, 'r' );
	assert.equal( out[ 2 ], tc.negcnt, 'negcnt' );
	assert.deepEqual( Array.from( out[ 1 ] ), [ tc.isuppz1 - 1, tc.isuppz2 - 1 ], 'ISUPPZ is 0-based: the reference\'s values minus one' );
});

test( 'zlar1v strided: subrange b1=1 bn=3 (0-based), wantnc=false', function t() {

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 1, 3, 3.9, 0.0, false, -1 );

	assert.equal( out[ 0 ][ 0 ], 0.0, 're(z[0])=0' );
	assert.equal( out[ 0 ][ 1 ], 0.0, 'im(z[0])=0' );
	assert.equal( out[ 0 ][ 8 ], 0.0, 're(z[4])=0' );
	assert.equal( out[ 0 ][ 9 ], 0.0, 'im(z[4])=0' );
	assert.equal( out[ 2 ], -1, 'negcnt = -1 when wantnc=false' );
	assert.ok( out[ 5 ] >= 1 && out[ 5 ] <= 3, 'r in [1,3] (0-based)' );
	assert.equal( out[ 1 ][ 0 ], 1, 'isuppz[0] = b1' );
	assert.equal( out[ 1 ][ 1 ], 3, 'isuppz[1] = bn' );
});

test( 'zlar1v strided: preset twist r=2 (0-based)', function t() {

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 4.0, 0.0, true, 2 );

	assert.equal( out[ 5 ], 2, 'r fixed to input' );
	assert.equal( out[ 0 ][ 4 ], 1.0, 're(z[2]) = 1' );
	assert.equal( out[ 0 ][ 5 ], 0.0, 'im(z[2]) = 0' );

	const rr = tridiagResid( td, te, 4.0, out[ 0 ], 1, 5 );
	assert.ok( rr < 1e-10, 'Rayleigh residual small: ' + rr );
});

test( 'zlar1v strided: huge gaptol truncates both sweeps', function t() {

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 4.0, 1.0e9, true, 2 );

	assert.equal( out[ 0 ][ 4 ], 1.0, 're(z[2])=1' );
	assert.equal( out[ 0 ][ 2 ], 0.0, 're(z[1])=0 (truncated back)' );
	assert.equal( out[ 0 ][ 6 ], 0.0, 're(z[3])=0 (truncated forward)' );
	assert.ok( out[ 1 ][ 0 ] > 0, 'isuppz[0] shrunk' );
	assert.ok( out[ 1 ][ 1 ] < 4, 'isuppz[1] shrunk' );
});

test( 'zlar1v strided: ISUPPZ is 0-based (support truncated to the twist row; the reference returns ISUPPZ = 3 3)', function t() {
	const factors = buildLDL( [ 4.0, 4.0, 4.0, 4.0, 4.0 ], [ 1.0, 1.0, 1.0, 1.0 ] );
	const out = runCase( factors, 5, 0, 4, 4.0, 1.0e9, true, 2 );
	assert.equal( out[ 5 ], 2, 'r is 0-based (the reference returns R = 3)' );
	assert.deepEqual( Array.from( out[ 1 ] ), [ 2, 2 ], 'ISUPPZ = [2,2], the 0-based row of the twist' );
});

test( 'zlar1v strided: gaptol truncates mid-sweep on both sides (no NaN), forward sweep and 1/ztz still run', function t() {
	let s3;

	// Eigenvalue 4 - 2*cos(pi/6) of tridiag(1,4,1): z = [1/2, -s3/2, 1, -s3/2, 1/2] with z(3) = 1.
	// With gaptol = 1.5 (|LD| = 1) each sweep keeps one entry and zeroes the next.
	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 5, 0, 4, 2.2679491924311229, 1.5, true, 2 );

	s3 = Math.sqrt( 3.0 ) / 2.0;
	assert.equal( out[ 0 ][ 0 ], 0.0, 'z[0] truncated (backward)' );
	assertClose( out[ 0 ][ 2 ], -s3, 1e-14, 'z[1]' );
	assert.equal( out[ 0 ][ 4 ], 1.0, 'z[2]' );
	assertClose( out[ 0 ][ 6 ], -s3, 1e-14, 'z[3] (forward sweep ran after backward truncation)' );
	assert.equal( out[ 0 ][ 8 ], 0.0, 'z[4] truncated (forward)' );
	assert.equal( out[ 1 ][ 0 ], 1, 'isuppz[0] (0-based)' );
	assert.equal( out[ 1 ][ 1 ], 3, 'isuppz[1] (0-based)' );
	assertClose( out[ 3 ], 2.5, 1e-14, 'ztz' );
	assertClose( out[ 6 ], 1.0 / Math.sqrt( 2.5 ), 1e-14, 'nrminv = 1/sqrt(ztz)' );
	assertClose( out[ 8 ], out[ 4 ] / 2.5, 1e-14, 'rqcorr = mingma/ztz' );
	assertClose( out[ 7 ], Math.abs( out[ 4 ] ) / Math.sqrt( 2.5 ), 1e-14, 'resid' );
});

test( 'zlar1v strided: NaN path with forward truncation still computes nrminv from ztz', function t() {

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

test( 'zlar1v strided: b1 != 0 initial WORK seed', function t() {

	const td = [ 5.0, 4.0, 3.0, 4.0, 5.0, 6.0 ];
	const te = [ 1.0, 0.8, 0.9, 0.7, 0.6 ];
	const factors = buildLDL( td, te );
	const out = runCase( factors, 6, 2, 5, 3.5, 0.0, true, -1 );

	assert.ok( out[ 5 ] >= 2 && out[ 5 ] <= 5, 'r in [2,5] (0-based)' );
	assert.ok( out[ 3 ] > 0, 'ztz > 0' );
	assert.equal( out[ 0 ][ 0 ], 0.0, 're(z[0])=0' );
	assert.equal( out[ 0 ][ 2 ], 0.0, 're(z[1])=0' );
	assert.equal( out[ 1 ][ 0 ], 2, 'isuppz[0] = b1' );
	assert.equal( out[ 1 ][ 1 ], 5, 'isuppz[1] = bn' );
});

test( 'zlar1v strided: stride support', function t() {
	let i;

	const td = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const te = [ 1.0, 1.0, 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const D2 = new Float64Array( 10 );
	const L2 = new Float64Array( 10 );
	const LD2 = new Float64Array( 10 );
	const LLD2 = new Float64Array( 10 );
	const Z2 = new Complex128Array( 10 );
	const Zv = reinterpret( Z2, 0 );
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
	zlar1v( 5, 0, 4, 4.0, D2, 2, 0, L2, 2, 0, LD2, 2, 0, LLD2, 2, 0, 1e-300, 0.0, Z2, 2, 0, true, negcnt, ztz, mingma, r, ISUPPZ, 1, 0, nrminv, resid, rqcorr, WORK, 1, 0 );

	const zr = new Float64Array( 2 * 5 );
	for ( i = 0; i < 5; i += 1 ) {
		zr[ 2 * i ] = Zv[ 4 * i ];
		zr[ ( 2 * i ) + 1 ] = Zv[ ( 4 * i ) + 1 ];
	}
	const rr = tridiagResid( td, te, 4.0, zr, 1, 5 );
	assert.ok( rr < 1e-10, 'strided z Rayleigh residual: ' + rr );
	assert.ok( ztz[ 0 ] > 0, 'ztz > 0' );
});

test( 'zlar1v strided: offset support', function t() {
	let i;

	const td = [ 2.0, 3.0, 2.0 ];
	const te = [ 1.0, 1.0 ];
	const factors = buildLDL( td, te );
	const D = new Float64Array( 5 );
	const L = new Float64Array( 5 );
	const LD = new Float64Array( 5 );
	const LLD = new Float64Array( 5 );
	const Z = new Complex128Array( 5 );
	const Zv = reinterpret( Z, 0 );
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
	zlar1v( 3, 0, 2, 4.0, D, 1, 2, L, 1, 2, LD, 1, 2, LLD, 1, 2, 1e-300, 0.0, Z, 1, 2, true, negcnt, ztz, mingma, r, ISUPPZ, 1, 0, nrminv, resid, rqcorr, WORK, 1, 0 );

	const zr = new Float64Array( 2 * 3 );
	for ( i = 0; i < 3; i += 1 ) {
		zr[ 2 * i ] = Zv[ 2 * ( 2 + i ) ];
		zr[ ( 2 * i ) + 1 ] = Zv[ ( 2 * ( 2 + i ) ) + 1 ];
	}
	const rr = tridiagResid( td, te, 4.0, zr, 1, 3 );
	assert.ok( rr < 1e-10, 'offset z Rayleigh residual: ' + rr );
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
	return [ N, 0, N - 1, 1.0, D, 1, 0, L, 1, 0, new Float64Array( 3 ), 1, 0, new Float64Array( 3 ), 1, 0, 1e-300, 0.0, new Complex128Array( N ), 1, 0, true, new Int32Array( 1 ), new Float64Array( 1 ), new Float64Array( 1 ), new Int32Array( [ -1 ] ), new Int32Array( 2 ), 1, 0, new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( 1 ), new Float64Array( lwork ), 1, 0 ]; // eslint-disable-line max-len
}

test( 'zlar1v strided: valid arguments return ISUPPZ', function t() {
	const args = validArgs( 3, 12 );
	const out = zlar1v.apply( null, args );
	assert.equal( out, args[ 26 ], 'returns ISUPPZ' );
	assert.ok( args[ 26 ][ 0 ] >= 0 && args[ 26 ][ 1 ] <= 2, 'support within [b1, bn]' );
	assert.equal( args[ 23 ][ 0 ] > 0, true, 'ztz > 0' );
});

test( 'zlar1v strided: throws a TypeError naming each argument of the wrong type', function t() {
	let args;
	let i;
	for ( i = 0; i < ORDINALS.length; i++ ) {
		args = validArgs( 3, 12 );
		args[ i ] = 'beep';
		assert.throws( function throws() {
			zlar1v.apply( null, args );
		}, {
			'name': 'TypeError',
			'message': new RegExp( '^invalid argument\\. ' + ORDINALS[ i ] + ' argument must be ' )
		}, 'argument ' + ( i + 1 ) );
	}
});

test( 'zlar1v strided: throws a RangeError if WORK is too short or strideWork is not 1', function t() {
	let args = validArgs( 3, 11 );
	assert.throws( function throws() {
		zlar1v.apply( null, args );
	}, RangeError );
	args = validArgs( 3, 13 );
	args[ 34 ] = 2;
	assert.throws( function throws() {
		zlar1v.apply( null, args );
	}, RangeError );
	args = validArgs( 3, 24 );
	args[ 33 ] = 2;
	assert.throws( function throws() {
		zlar1v.apply( null, args );
	}, /strideWork/ );
});

test( 'zlar1v strided: N = 0 still requires one WORK element (WORK(1) holds MINGMA)', function t() {
	let args = validArgs( 0, 0 );
	assert.throws( function throws() {
		zlar1v.apply( null, args );
	}, RangeError );
	args = validArgs( 0, 1 );
	assert.equal( zlar1v.apply( null, args ), args[ 26 ], 'returns ISUPPZ' );
	assert.equal( args[ 23 ][ 0 ], 1.0, 'ztz' );
	assert.equal( args[ 24 ][ 0 ], 0.0, 'mingma is read from WORK(1), not out of bounds' );
});
