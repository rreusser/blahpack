// MODULES //

import { readFileSync } from 'node:fs';
import path from 'node:path';
import test from 'node:test';
import assert from 'node:assert/strict';
import { EXACT } from '../../../../test/harness/exact.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaqr3 from './../lib/strided.js';

// FIXTURES //

import _8x8_nw3 from './fixtures/8x8_nw3.json' with { type: 'json' };
import _8x8_nw4_no_schur from './fixtures/8x8_nw4_no_schur.json' with { type: 'json' };
import deflation_boundary_1 from './fixtures/deflation_boundary_1.json' with { type: 'json' };
import deflation_boundary_2 from './fixtures/deflation_boundary_2.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, scale, msg ) {
	const relErr = Math.abs( actual - expected ) / scale;
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
}

function maxAbs( arr ) {
	let scale;
	let i;
	scale = 0.0;
	for ( i = 0; i < arr.length; i++ ) {
		scale = Math.max( scale, Math.abs( arr[ i ] ) );
	}
	return ( scale === 0.0 ) ? 1.0 : scale;
}

/**
* Asserts that two arrays agree normwise: each error divided by the array's largest |expected|.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - normwise tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' );
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Asserts that an output matches its Fortran fixture: bit for bit in the reference-exact mode, normwise otherwise.
*
* In the default mode zlarfg's dznrm2 keeps its own summation order (ticket 0133), so entries at rounding level
* differ from the reference.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - normwise tolerance (default mode)
* @param {string} msg - assertion message
*/
function assertFixture( actual, expected, tol, msg ) {
	if ( EXACT ) {
		assert.deepStrictEqual( Array.from( actual ), Array.from( expected ), msg );
		return;
	}
	assertArrayClose( actual, expected, tol, msg );
}

function makeMatrix( N ) {
	return {
		data: new Complex128Array( N * N ),
		s1: 1,
		s2: N,
		offset: 0
	};
}

function mset( m, N, i, j, re, im ) {
	const mv = reinterpret( m.data, 0 );
	const idx = ( m.offset + i * m.s1 + j * m.s2 ) * 2;
	mv[ idx ] = re;
	mv[ idx + 1 ] = im;
}

function getFlat( m ) {
	return Array.from( reinterpret( m.data, 0 ) );
}

function buildHess8( Hm ) {
	const n = 8;
	mset( Hm, n, 0, 0, 8.0, 0.5 );
	mset( Hm, n, 0, 1, 1.0, -0.5 );
	mset( Hm, n, 0, 2, 0.5, 0.0 );
	mset( Hm, n, 0, 3, 0.25, 0.1 );
	mset( Hm, n, 1, 0, 1.0, 0.0 );
	mset( Hm, n, 1, 1, 7.0, -0.5 );
	mset( Hm, n, 1, 2, 1.0, 0.5 );
	mset( Hm, n, 1, 3, 0.5, 0.0 );
	mset( Hm, n, 1, 4, 0.25, 0.0 );
	mset( Hm, n, 2, 1, 0.8, 0.1 );
	mset( Hm, n, 2, 2, 6.0, 1.0 );
	mset( Hm, n, 2, 3, 1.0, -0.3 );
	mset( Hm, n, 2, 4, 0.5, 0.0 );
	mset( Hm, n, 2, 5, 0.2, 0.0 );
	mset( Hm, n, 3, 2, 0.7, -0.2 );
	mset( Hm, n, 3, 3, 5.0, -1.0 );
	mset( Hm, n, 3, 4, 1.0, 0.5 );
	mset( Hm, n, 3, 5, 0.4, 0.0 );
	mset( Hm, n, 3, 6, 0.1, 0.0 );
	mset( Hm, n, 4, 3, 0.6, 0.1 );
	mset( Hm, n, 4, 4, 4.0, 0.0 );
	mset( Hm, n, 4, 5, 1.0, -0.5 );
	mset( Hm, n, 4, 6, 0.3, 0.0 );
	mset( Hm, n, 4, 7, 0.1, 0.0 );
	mset( Hm, n, 5, 4, 0.5, -0.1 );
	mset( Hm, n, 5, 5, 3.0, 0.5 );
	mset( Hm, n, 5, 6, 1.0, 0.5 );
	mset( Hm, n, 5, 7, 0.2, 0.0 );
	mset( Hm, n, 6, 5, 0.4, 0.05 );
	mset( Hm, n, 6, 6, 2.0, -0.5 );
	mset( Hm, n, 6, 7, 1.0, -0.5 );
	mset( Hm, n, 7, 6, 0.3, -0.1 );
	mset( Hm, n, 7, 7, 1.0, 1.0 );
}

// TESTS //

test( 'zlaqr3: main export is a function', function t() {
	assert.strictEqual( typeof zlaqr3, 'function' );
});

test( 'zlaqr3: 8x8 with NW=3', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const tc = _8x8_nw3;
	const n = 8;
	const nw = 3;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( nw );
	const Tm = makeMatrix( nw );
	const WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );
	let i;

	buildHess8( Hm );

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	ns[ 0 ] = 0;
	nd[ 0 ] = 0;
	zlaqr3( true, true, n, 0, 7, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, 7, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 );

	assert.equal( ns[ 0 ], tc.ns );
	assert.equal( nd[ 0 ], tc.nd );
	assertFixture( getFlat( Hm ), tc.H, 1e-10, 'H' );
	assertFixture( getFlat( Zm ), tc.Z, 1e-10, 'Z' );
	assertFixture( Array.from( reinterpret( SH, 0 ) ).slice( 0, 2 * n ), tc.SH, 1e-10, 'SH' );
});

test( 'zlaqr3: 8x8 NW=4, no Schur form', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const tc = _8x8_nw4_no_schur;
	const n = 8;
	const nw = 4;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( nw );
	const Tm = makeMatrix( nw );
	const WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );

	buildHess8( Hm );

	ns[ 0 ] = 0;
	nd[ 0 ] = 0;
	zlaqr3( false, false, n, 0, 7, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, 7, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 );

	assert.equal( ns[ 0 ], tc.ns );
	assert.equal( nd[ 0 ], tc.nd );
	assertFixture( Array.from( reinterpret( SH, 0 ) ).slice( 0, 2 * n ), tc.SH, 1e-10, 'SH' );
});

test( 'zlaqr3: quick return for ktop > kbot', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const n = 4;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( 2 );
	const Tm = makeMatrix( 2 );
	const WVm = { data: new Complex128Array( n * 2 ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );

	ns[ 0 ] = 0;
	nd[ 0 ] = 0;
	zlaqr3( true, true, n, 4, 2, 2, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, n - 1, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, 2, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 );

	assert.equal( ns[ 0 ], 0, 'ns=0 for ktop > kbot' );
	assert.equal( nd[ 0 ], 0, 'nd=0 for ktop > kbot' );
});

test( 'zlaqr3: quick return for nw < 1', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const n = 4;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( 1 );
	const Tm = makeMatrix( 1 );
	const WVm = { data: new Complex128Array( n ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );

	ns[ 0 ] = 0;
	nd[ 0 ] = 0;
	zlaqr3( true, true, n, 0, 3, 0, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, n - 1, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, 1, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 );

	assert.equal( ns[ 0 ], 0, 'ns=0 for nw=0' );
	assert.equal( nd[ 0 ], 0, 'nd=0 for nw=0' );
});

test( 'zlaqr3: 1x1 deflation window with deflation', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const n = 4;
	const nw = 1;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( nw );
	const Tm = makeMatrix( nw );
	const WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );
	let i;

	mset( Hm, n, 0, 0, 10.0, 0.0 );
	mset( Hm, n, 0, 1, 1.0, 0.0 );
	mset( Hm, n, 0, 2, 0.5, 0.0 );
	mset( Hm, n, 0, 3, 0.2, 0.0 );
	mset( Hm, n, 1, 0, 1.0, 0.0 );
	mset( Hm, n, 1, 1, 8.0, 0.0 );
	mset( Hm, n, 1, 2, 1.0, 0.0 );
	mset( Hm, n, 1, 3, 0.3, 0.0 );
	mset( Hm, n, 2, 1, 0.5, 0.0 );
	mset( Hm, n, 2, 2, 5.0, 0.0 );
	mset( Hm, n, 2, 3, 1.0, 0.0 );
	mset( Hm, n, 3, 2, 1e-20, 0.0 );
	mset( Hm, n, 3, 3, 2.0, 0.0 );

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	ns[ 0 ] = 0;
	nd[ 0 ] = 0;
	zlaqr3( true, true, n, 0, 3, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, n - 1, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 );

	assert.equal( nd[ 0 ], 1, 'nd=1 for deflatable 1x1 window' );
	assert.equal( ns[ 0 ], 0, 'ns=0 when deflated' );
});

test( 'zlaqr3: 1x1 deflation window without deflation', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const n = 4;
	const nw = 1;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( nw );
	const Tm = makeMatrix( nw );
	const WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );
	let i;

	mset( Hm, n, 0, 0, 10.0, 0.0 );
	mset( Hm, n, 0, 1, 1.0, 0.0 );
	mset( Hm, n, 0, 2, 0.5, 0.0 );
	mset( Hm, n, 0, 3, 0.2, 0.0 );
	mset( Hm, n, 1, 0, 1.0, 0.0 );
	mset( Hm, n, 1, 1, 8.0, 0.0 );
	mset( Hm, n, 1, 2, 1.0, 0.0 );
	mset( Hm, n, 1, 3, 0.3, 0.0 );
	mset( Hm, n, 2, 1, 0.5, 0.0 );
	mset( Hm, n, 2, 2, 5.0, 0.0 );
	mset( Hm, n, 2, 3, 1.0, 0.0 );
	mset( Hm, n, 3, 2, 2.0, 0.0 );
	mset( Hm, n, 3, 3, 2.0, 0.0 );

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	ns[ 0 ] = 0;
	nd[ 0 ] = 0;
	zlaqr3( true, true, n, 0, 3, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, n - 1, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 );

	assert.equal( nd[ 0 ], 0, 'nd=0 for non-deflatable 1x1 window' );
	assert.equal( ns[ 0 ], 1, 'ns=1 when not deflated' );
});

test( 'zlaqr3: 8x8 NW=6, large deflation window', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const n = 8;
	const nw = 6;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( nw );
	const Tm = makeMatrix( nw );
	const WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );
	let i;

	buildHess8( Hm );

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	ns[ 0 ] = 0;
	nd[ 0 ] = 0;
	zlaqr3( true, true, n, 0, 7, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, 7, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 );

	assert.ok( ns[ 0 ] >= 0, 'ns >= 0' );
	assert.ok( nd[ 0 ] >= 0, 'nd >= 0' );
	assert.ok( ns[ 0 ] + nd[ 0 ] <= nw, 'ns + nd <= nw' );
});

test( 'zlaqr3: 8x8 NW=4 with partial deflation (ns<jw path)', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const n = 8;
	const nw = 4;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( nw );
	const Tm = makeMatrix( nw );
	const WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );
	let i, j;

	// Build matrix with tiny subdiagonal near bottom to encourage deflation
	for ( i = 0; i < n; i++ ) {
		mset( Hm, n, i, i, ( n - i ) * 10.0, 0.1 * i );
		if ( i < n - 1 ) {
			mset( Hm, n, i + 1, i, ( i >= n - 2 ) ? 1e-15 : 0.5, 0.0 );
		}
		for ( j = i + 1; j < Math.min( i + 3, n ); j++ ) {
			mset( Hm, n, i, j, 0.2 / ( j - i ), 0.0 );
		}
	}

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	ns[ 0 ] = 0;
	nd[ 0 ] = 0;
	zlaqr3( true, true, n, 0, 7, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, 7, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 );

	// Should have some deflation
	assert.ok( nd[ 0 ] >= 1, 'at least 1 deflated eigenvalue' );
	assert.ok( ns[ 0 ] < nw, 'ns < nw (partial deflation)' );
	assert.ok( ns[ 0 ] + nd[ 0 ] <= nw, 'ns + nd <= nw' );
});

test( 'zlaqr3: 8x8 with NW=4 and wantt=true', function t() {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const n = 8;
	const nw = 4;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( nw );
	const Tm = makeMatrix( nw );
	const WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );
	let i;

	buildHess8( Hm );

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	ns[ 0 ] = 0;
	nd[ 0 ] = 0;
	zlaqr3( true, true, n, 0, 7, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, 7, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 );

	assert.ok( ns[ 0 ] >= 0, 'ns >= 0' );
	assert.ok( nd[ 0 ] >= 0, 'nd >= 0' );
	assert.ok( ns[ 0 ] + nd[ 0 ] <= nw, 'ns + nd <= nw' );
});

// PROPERTY TESTS //

/**
* Returns an N-by-N complex upper Hessenberg matrix (column-major) with pseudo-random entries.
*
* @private
* @param {PositiveInteger} N - order
* @param {integer} seed - seed
* @returns {Complex128Array} matrix
*/
function randomHess( N, seed ) {
	const H = new Complex128Array( N * N );
	const hv = reinterpret( H, 0 );
	let i;
	let j;
	let k;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			for ( k = 0; k < 2; k++ ) {
				seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
				hv[ ( 2 * ( i + ( j * N ) ) ) + k ] = ( seed / 2147483648 ) - 0.5;
			}
		}
	}
	return H;
}

/**
* Sets the (i,j) element (0-based) of a column-major N-by-N complex matrix.
*
* @private
* @param {Complex128Array} A - matrix
* @param {PositiveInteger} N - order
* @param {integer} i - row
* @param {integer} j - column
* @param {number} re - real part
* @param {number} im - imaginary part
*/
function setEl( A, N, i, j, re, im ) {
	const av = reinterpret( A, 0 );
	av[ 2 * ( i + ( j * N ) ) ] = re;
	av[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = im;
}

/**
* Runs zlaqr3 (column-major, Z = I on entry, iloz = 0, ihiz = N - 1) and checks that it applied a unitary similarity: Z unitary and Z * Hout * Z^H = Hin.
*
* @private
* @param {Complex128Array} Hin - input upper Hessenberg matrix
* @param {PositiveInteger} N - order
* @param {Object} opts - `wantt`, `ktop`, `kbot`, `nw`, and optionally `lwork` (default 10*N*N)
* @returns {Object} `ns`, `nd`, and the outputs `H`, `Z`, `SH`
*/
function runAndCheckSimilarity( Hin, N, opts ) {
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const H = new Complex128Array( reinterpret( Hin, 0 ) );
	const Z = new Complex128Array( N * N );
	const SH = new Complex128Array( N );
	const hin = reinterpret( Hin, 0 );
	let anorm;
	let maxr;
	let rr;
	let ri;
	let hv;
	let zv;
	let pr;
	let pi;
	let i;
	let j;
	let k;
	let l;
	for ( i = 0; i < N; i++ ) {
		setEl( Z, N, i, i, 1.0, 0.0 );
	}
	zlaqr3( opts.wantt, true, N, opts.ktop, opts.kbot, opts.nw, H, 1, N, 0, 0, N - 1, Z, 1, N, 0, ns, nd, SH, 1, 0, new Complex128Array( N * N ), 1, N, 0, N, new Complex128Array( N * N ), 1, N, 0, N, new Complex128Array( N * N ), 1, N, 0, new Complex128Array( opts.lwork || ( 10 * N * N ) ), 1, 0 ); // eslint-disable-line max-len
	hv = reinterpret( H, 0 );
	zv = reinterpret( Z, 0 );
	anorm = 0.0;
	for ( i = 0; i < 2 * N * N; i++ ) {
		anorm = Math.max( anorm, Math.abs( hin[ i ] ) );
	}

	// Z^H * Z = I:
	maxr = 0.0;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			rr = ( i === j ) ? -1.0 : 0.0;
			ri = 0.0;
			for ( k = 0; k < N; k++ ) {
				rr += ( zv[ 2 * ( k + ( i * N ) ) ] * zv[ 2 * ( k + ( j * N ) ) ] ) + ( zv[ ( 2 * ( k + ( i * N ) ) ) + 1 ] * zv[ ( 2 * ( k + ( j * N ) ) ) + 1 ] ); // eslint-disable-line max-len
				ri += ( zv[ 2 * ( k + ( i * N ) ) ] * zv[ ( 2 * ( k + ( j * N ) ) ) + 1 ] ) - ( zv[ ( 2 * ( k + ( i * N ) ) ) + 1 ] * zv[ 2 * ( k + ( j * N ) ) ] ); // eslint-disable-line max-len
			}
			maxr = Math.max( maxr, Math.abs( rr ), Math.abs( ri ) );
		}
	}
	assert.ok( maxr <= 1e-13 * N, 'Z unitary (max residual ' + maxr + ')' );

	// Z * Hout * Z^H - Hin = 0:
	maxr = 0.0;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			rr = -hin[ 2 * ( i + ( j * N ) ) ];
			ri = -hin[ ( 2 * ( i + ( j * N ) ) ) + 1 ];
			for ( k = 0; k < N; k++ ) {
				// P = Z(i,k) * Hout(k,l), summed against conj( Z(j,l) ):
				for ( l = 0; l < N; l++ ) {
					pr = ( zv[ 2 * ( i + ( k * N ) ) ] * hv[ 2 * ( k + ( l * N ) ) ] ) - ( zv[ ( 2 * ( i + ( k * N ) ) ) + 1 ] * hv[ ( 2 * ( k + ( l * N ) ) ) + 1 ] ); // eslint-disable-line max-len
					pi = ( zv[ 2 * ( i + ( k * N ) ) ] * hv[ ( 2 * ( k + ( l * N ) ) ) + 1 ] ) + ( zv[ ( 2 * ( i + ( k * N ) ) ) + 1 ] * hv[ 2 * ( k + ( l * N ) ) ] ); // eslint-disable-line max-len
					rr += ( pr * zv[ 2 * ( j + ( l * N ) ) ] ) + ( pi * zv[ ( 2 * ( j + ( l * N ) ) ) + 1 ] );
					ri += ( pi * zv[ 2 * ( j + ( l * N ) ) ] ) - ( pr * zv[ ( 2 * ( j + ( l * N ) ) ) + 1 ] );
				}
			}
			maxr = Math.max( maxr, Math.abs( rr ), Math.abs( ri ) );
		}
	}
	assert.ok( maxr <= 1e-13 * N * Math.max( anorm, 1.0 ), 'Z * H * Z^H = H0 (max residual ' + maxr + ')' );

	// Hout stays upper Hessenberg:
	for ( j = 0; j < N; j++ ) {
		for ( i = j + 2; i < N; i++ ) {
			assert.strictEqual( hv[ 2 * ( i + ( j * N ) ) ], 0.0, 'H(' + i + ',' + j + ') re' );
			assert.strictEqual( hv[ ( 2 * ( i + ( j * N ) ) ) + 1 ], 0.0, 'H(' + i + ',' + j + ') im' );
		}
	}
	assert.ok( ns[ 0 ] + nd[ 0 ] <= Math.min( opts.nw, opts.kbot - opts.ktop + 1 ), 'ns + nd <= jw' );
	return {
		'ns': ns[ 0 ],
		'nd': nd[ 0 ],
		'H': H,
		'Z': Z,
		'SH': SH
	};
}

test( 'zlaqr3: window covering the whole active block (KWTOP = KTOP, S = 0) deflates everything', function t() {
	const N = 6;
	const r = runAndCheckSimilarity( randomHess( N, 3 ), N, {
		'wantt': true,
		'ktop': 0,
		'kbot': N - 1,
		'nw': N
	});

	// With S = 0 every eigenvalue of the window passes the deflation test:
	assert.strictEqual( r.ns, 0, 'ns' );
	assert.strictEqual( r.nd, N, 'nd' );
});

test( 'zlaqr3: negligible spike deflates the whole window (NS = 0 resets S), wantt = false', function t() {
	const N = 8;
	const H = randomHess( N, 5 );
	let r;
	setEl( H, N, 4, 3, 1e-20, 0.0 );
	r = runAndCheckSimilarity( H, N, {
		'wantt': false,
		'ktop': 0,
		'kbot': N - 1,
		'nw': 4
	});
	assert.strictEqual( r.ns, 0, 'ns' );
	assert.strictEqual( r.nd, 4, 'nd' );

	// H(KWTOP,KWTOP-1) = S * conj( V(1,1) ) with S reset to zero (zlaqr3.f: IF( NS.EQ.0 ) S = ZERO):
	assert.ok( reinterpret( r.H, 0 )[ 2 * ( 4 + ( 3 * N ) ) ] === 0.0, 'spike re' );
	assert.ok( reinterpret( r.H, 0 )[ ( 2 * ( 4 + ( 3 * N ) ) ) + 1 ] === 0.0, 'spike im' );
});

test( 'zlaqr3: active block above the bottom of H updates the horizontal slab (wantt, KBOT < N)', function t() {
	const N = 8;
	const H = randomHess( N, 7 );
	let r;
	setEl( H, N, 6, 5, 0.0, 0.0 ); // H(KBOT+1,KBOT) = 0 delimits the active block
	setEl( H, N, 3, 2, 1e-20, 0.0 );
	r = runAndCheckSimilarity( H, N, {
		'wantt': true,
		'ktop': 0,
		'kbot': 5,
		'nw': 3
	});
	assert.strictEqual( r.ns, 0, 'ns' );
	assert.strictEqual( r.nd, 3, 'nd' );
});

test( 'zlaqr3: zero diagonal in the Schur form falls back to |S| in the deflation test', function t() {
	const N = 6;
	const H = new Complex128Array( N * N );
	let r;
	let i;
	let j;

	// Leading 3x3 block is nonzero; the 3x3 window H(4:6,4:6) is zero with spike S = H(4,3) = 1:
	for ( j = 0; j < 3; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, 2 ); i++ ) {
			setEl( H, N, i, j, 1.0 + i + j, 0.5 );
		}
	}
	setEl( H, N, 3, 2, 1.0, 0.0 );
	r = runAndCheckSimilarity( H, N, {
		'wantt': true,
		'ktop': 0,
		'kbot': N - 1,
		'nw': 3
	});

	// T(3,3) = T(2,2) = 0 so FOO = |S|; V = I so |S*V(1,k)| = 0 deflates k = 3, 2, but not k = 1:
	assert.strictEqual( r.ns, 1, 'ns' );
	assert.strictEqual( r.nd, 2, 'nd' );
});

test( 'zlaqr3: deflation window larger than NMIN = 75 uses zlaqr4', function t() {
	const N = 80;
	const r = runAndCheckSimilarity( randomHess( N, 11 ), N, {
		'wantt': true,
		'ktop': 0,
		'kbot': N - 1,
		'nw': 78
	});
	assert.ok( r.ns > 0, 'ns > 0' );
});

test( 'zlaqr3: the reference minimum 2*JW suffices for a deflation window wider than 32, where ZGEHRD/ZUNMHR would block (ticket 0100)', function t() {
	const N = 80;
	const jw = 78;
	let opt;
	let lo;
	let a;
	let b;
	let i;
	function opts( lwork ) {
		return {
			'wantt': true,
			'ktop': 0,
			'kbot': N - 1,
			'nw': jw,
			'lwork': lwork
		};
	}
	opt = runAndCheckSimilarity( randomHess( N, 11 ), N, opts( ( 33 * jw ) + 4160 ) );

	// On the old code this threw (minimum 33*JW + 2080); runAndCheckSimilarity checks Z unitary and Z*H*Z^H = H0:
	lo = runAndCheckSimilarity( randomHess( N, 11 ), N, opts( 2 * jw ) );
	assert.ok( opt.ns > 32, 'ns > 32 (blocked ZGEHRD path with room for it)' );
	assert.strictEqual( lo.ns, opt.ns, 'ns' );
	assert.strictEqual( lo.nd, opt.nd, 'nd' );
	a = reinterpret( lo.SH, 0 );
	b = reinterpret( opt.SH, 0 );
	for ( i = 0; i < 2 * N; i++ ) {
		assert.ok( Math.abs( a[ i ] - b[ i ] ) <= 1e-10, 'SH[' + i + ']' );
	}

	// One below the reference's minimum 2*JW throws:
	assert.throws( function throws() {
		runAndCheckSimilarity( randomHess( N, 11 ), N, opts( ( 2 * jw ) - 1 ) );
	}, /WORK array must have at least 156 elements/ );
});

test( 'zlaqr3: the minimum WORK follows JW = min( NW, KBOT-KTOP+1 ), not NW (ticket 0096)', function t() {
	const N = 8;
	const r = runAndCheckSimilarity( randomHess( N, 3 ), N, {
		'wantt': true,
		'ktop': 0,
		'kbot': N - 1,
		'nw': 20,
		'lwork': 16
	});
	assert.ok( r.ns + r.nd <= N, 'ns + nd <= jw' );
	assert.throws( function throws() {
		runAndCheckSimilarity( randomHess( N, 3 ), N, {
			'wantt': true,
			'ktop': 0,
			'kbot': N - 1,
			'nw': 20,
			'lwork': 15
		});
	}, RangeError );
});

test( 'zlaqr3: 5x5 NW=3, a huge deflated eigenvalue whose Schur vector mixes all rows (the spike reflection updates every row of V)', function t() {
	const tc = readFileSync( path.join( import.meta.dirname, '..', '..', '..', '..', 'test', 'fixtures', 'zlaqr3.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) { // eslint-disable-line max-len
		return JSON.parse( line );
	}).find( function find( c ) {
		return c.name === '5x5_nw3_huge_deflated_mixed';
	});
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const n = 5;
	const nw = 3;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( nw );
	const Tm = makeMatrix( nw );
	const WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );
	let i;

	// The window H(3:5,3:5) has an eigenvalue near 1e10; the spike is H(3,2) = 1e-8:
	mset( Hm, n, 0, 0, 1.0, 0.0 );
	mset( Hm, n, 0, 1, 2.0, 1.0 );
	mset( Hm, n, 0, 2, 3.0, 0.0 );
	mset( Hm, n, 0, 3, 4.0, 0.0 );
	mset( Hm, n, 0, 4, 5.0, 0.0 );
	mset( Hm, n, 1, 0, 0.5, 0.0 );
	mset( Hm, n, 1, 1, 1.5, 0.0 );
	mset( Hm, n, 1, 2, 4.0, 0.0 );
	mset( Hm, n, 1, 3, 5.0, 0.0 );
	mset( Hm, n, 1, 4, 6.0, 0.0 );
	mset( Hm, n, 2, 1, 1.0e-8, 0.0 );
	mset( Hm, n, 2, 2, 3333333335.0, 0.0 );
	mset( Hm, n, 2, 3, 4714045207.0, 0.0 );
	mset( Hm, n, 2, 4, 0.5, 0.25 );
	mset( Hm, n, 3, 2, 4714045207.0, 0.0 );
	mset( Hm, n, 3, 3, 6666666667.0, 0.0 );
	mset( Hm, n, 3, 4, 0.7, 0.0 );
	mset( Hm, n, 4, 3, 1.0, 0.0 );
	mset( Hm, n, 4, 4, 3.0, 1.0 );
	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	zlaqr3( true, true, n, 0, n - 1, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, n - 1, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 ); // eslint-disable-line max-len

	assert.equal( ns[ 0 ], tc.ns );
	assert.equal( nd[ 0 ], tc.nd );
	assertFixture( Array.from( reinterpret( SH, 0 ) ), tc.SH, 1e-12, 'SH' );

	if ( EXACT ) {
		assert.deepStrictEqual( getFlat( Hm ), tc.H, 'H' );
		assert.deepStrictEqual( getFlat( Zm ), tc.Z, 'Z' );
		return;
	}

	// The last Schur vector (of the huge, deflated eigenvalue) is fixed only up
	// to a unit complex factor, and that factor is not well conditioned here (a
	// one-ulp change of the input rotates it). In the default mode zlarfg's
	// dznrm2 keeps its own summation order (ticket 0133), so compare that
	// column of H and Z by modulus, and every other entry normwise:
	assertArrayClose( getFlat( Hm ).slice( 0, 2 * n * ( n - 1 ) ), tc.H.slice( 0, 2 * n * ( n - 1 ) ), 1e-12, 'H(:,1:4)' ); // eslint-disable-line max-len
	assertArrayClose( getFlat( Zm ).slice( 0, 2 * n * ( n - 1 ) ), tc.Z.slice( 0, 2 * n * ( n - 1 ) ), 1e-12, 'Z(:,1:4)' ); // eslint-disable-line max-len
	assertArrayClose( getFlat( Hm ).slice( 2 * ( ( n * n ) - 1 ) ), tc.H.slice( 2 * ( ( n * n ) - 1 ) ), 1e-12, 'H(5,5)' ); // eslint-disable-line max-len
	// Moduli are judged at the scale of the whole matrix: H holds entries near
	// 1e10, so a small |H(i,4)| carries the rounding of the whole matrix:
	for ( i = 0; i < n; i++ ) {
		assertClose( cabsAt( getFlat( Zm ), n * ( n - 1 ) + i ), cabsAt( tc.Z, n * ( n - 1 ) + i ), 1e-12, maxAbs( tc.Z ), '|Z(' + i + ',4)|' ); // eslint-disable-line max-len
		if ( i < n - 1 ) {
			assertClose( cabsAt( getFlat( Hm ), n * ( n - 1 ) + i ), cabsAt( tc.H, n * ( n - 1 ) + i ), 1e-12, maxAbs( tc.H ), '|H(' + i + ',4)|' ); // eslint-disable-line max-len
		}
	}

	/**
	* Returns the modulus of the k-th complex entry of an interleaved array.
	*
	* @private
	* @param {Array} arr - interleaved real and imaginary parts
	* @param {integer} k - complex index
	* @returns {number} modulus
	*/
	function cabsAt( arr, k ) {
		return Math.hypot( arr[ 2 * k ], arr[ ( 2 * k ) + 1 ] );
	}
});

test( 'zlaqr3: deflation tests decide at their boundaries (spike = ULP*FOO exactly deflates)', function t() {
	// N = 4, KTOP = 1, KBOT = 4. Case 1: NW = 1 and CABS1(H(4,3)) = ULP*CABS1(H(4,4)). Case 2: NW = 2, the window H(3:4,3:4) is upper triangular (identity Schur vectors) and CABS1(H(3,2)) = ULP*CABS1(H(3,3)). The reference deflates both.
	const fixtures = [ deflation_boundary_1, deflation_boundary_2 ];
	const n = 4;
	let WORK;
	let out;
	let tc;
	let nw;
	let Hm;
	let Zm;
	let Vm;
	let Tm;
	let WVm;
	let SH;
	let ns;
	let nd;
	let i;
	let k;
	for ( k = 0; k < 2; k++ ) {
		tc = fixtures[ k ];
		nw = k + 1;
		ns = new Int32Array( 1 );
		nd = new Int32Array( 1 );
		Hm = makeMatrix( n );
		Zm = makeMatrix( n );
		Vm = makeMatrix( nw );
		Tm = makeMatrix( nw );
		WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
		SH = new Complex128Array( n );
		WORK = new Complex128Array( n * n );
		mset( Hm, n, 0, 0, 5.0, 0.0 );
		mset( Hm, n, 0, 1, 2.0, 1.0 );
		mset( Hm, n, 0, 2, 0.5, 0.0 );
		mset( Hm, n, 0, 3, 0.25, 0.0 );
		mset( Hm, n, 1, 0, 1.0, 0.0 );
		mset( Hm, n, 1, 1, 4.0, 0.0 );
		mset( Hm, n, 1, 2, 1.5, 0.0 );
		mset( Hm, n, 1, 3, 0.75, -0.25 );
		mset( Hm, n, 2, 3, 1.0, 0.0 );
		if ( k === 0 ) {
			mset( Hm, n, 2, 1, 0.5, 0.0 );
			mset( Hm, n, 2, 2, 3.0, 0.0 );
			mset( Hm, n, 3, 2, Math.pow( 2.0, -52 ), 0.0 );
			mset( Hm, n, 3, 3, 1.0, 0.0 );
		} else {
			mset( Hm, n, 2, 1, Math.pow( 2.0, -53 ), Math.pow( 2.0, -53 ) );
			mset( Hm, n, 2, 2, 0.5, 0.5 );
			mset( Hm, n, 3, 3, 2.0, 1.0 );
		}
		for ( i = 0; i < n; i++ ) {
			mset( Zm, n, i, i, 1.0, 0.0 );
		}
		zlaqr3( true, true, n, 0, n - 1, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, n - 1, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 ); // eslint-disable-line max-len
		assert.equal( ns[ 0 ], tc.ns, tc.name + ': ns' );
		assert.equal( nd[ 0 ], tc.nd, tc.name + ': nd' );
		out = [ [ getFlat( Hm ), tc.H, 'H' ], [ getFlat( Zm ), tc.Z, 'Z' ], [ Array.from( reinterpret( SH, 0 ) ), tc.SH, 'SH' ] ];
		for ( i = 0; i < out.length; i++ ) {
			assert.equal( out[ i ][ 0 ].length, out[ i ][ 1 ].length, tc.name + ': ' + out[ i ][ 2 ] + ' length' );
			assert.ok( out[ i ][ 0 ].every( function same( v, j ) {
				return v === out[ i ][ 1 ][ j ];
			}), tc.name + ': ' + out[ i ][ 2 ] + ' matches the reference exactly' );
		}
	}
});

test( 'zlaqr3: the undeflated eigenvalues are sorted by decreasing |re|+|im| (the sort swaps), and Z*H*Z^H reconstructs H', function t() {
	var Hin;
	var Hv;
	var Zv;
	var SHv;
	var scale;
	var trRe;
	var trIm;
	var sRe;
	var sIm;
	var err;
	var re;
	var im;
	var a;
	var b;
	var i;
	var j;
	var k;
	var l;
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const n = 8;
	const nw = 6;
	const diag = [ [ -10, -1 ], [ 5, 0 ], [ 1, -1 ], [ -9, 1 ], [ 4, 2 ], [ -2, 0 ], [ 7, -2 ], [ -9, 0 ] ];
	const sub = [ 0.5, 1e-12, 0.4, 0.6, 0.8, 0.1, 0.4 ];
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const Vm = makeMatrix( nw );
	const Tm = makeMatrix( nw );
	const WVm = { data: new Complex128Array( n * nw ), s1: 1, s2: n, offset: 0 };
	const SH = new Complex128Array( n );
	const WORK = new Complex128Array( n * n );

	// Window rows/cols 2..7 (0-based) with spike H(2,1) = 1e-12: two eigenvalues deflate, four do not, and the deflation pass leaves the four out of magnitude order, so the selection sort moves (1-based) 4 -> 1 and 3 -> 2.
	for ( i = 0; i < n; i++ ) {
		mset( Hm, n, i, i, diag[ i ][ 0 ], diag[ i ][ 1 ] );
		for ( j = i + 1; j < n; j++ ) {
			mset( Hm, n, i, j, 0.3 / ( j - i ), 0.1 * ( j - i ) );
		}
		if ( i < n - 1 ) {
			mset( Hm, n, i + 1, i, sub[ i ], 0.0 );
		}
		mset( Zm, n, i, i, 1.0, 0.0 );
	}
	Hin = getFlat( Hm );
	zlaqr3( true, true, n, 0, n - 1, nw, Hm.data, Hm.s1, Hm.s2, Hm.offset, 0, n - 1, Zm.data, Zm.s1, Zm.s2, Zm.offset, ns, nd, SH, 1, 0, Vm.data, Vm.s1, Vm.s2, Vm.offset, nw, Tm.data, Tm.s1, Tm.s2, Tm.offset, n, WVm.data, WVm.s1, WVm.s2, WVm.offset, WORK, 1, 0 ); // eslint-disable-line max-len
	assert.equal( ns[ 0 ], 4, 'ns' );
	assert.equal( nd[ 0 ], 2, 'nd' );

	// The shifts SH(kwtop..kwtop+ns-1) (0-based 2..5) are in decreasing |re|+|im|:
	SHv = reinterpret( SH, 0 );
	for ( k = 2; k < 5; k++ ) {
		a = Math.abs( SHv[ 2 * k ] ) + Math.abs( SHv[ ( 2 * k ) + 1 ] );
		b = Math.abs( SHv[ 2 * ( k + 1 ) ] ) + Math.abs( SHv[ ( 2 * ( k + 1 ) ) + 1 ] );
		assert.ok( a >= b, 'SH[' + k + '] (' + a + ') >= SH[' + ( k + 1 ) + '] (' + b + ')' );
	}

	// The window eigenvalues SH(2..7) sum to the window trace:
	trRe = 0.0;
	trIm = 0.0;
	sRe = 0.0;
	sIm = 0.0;
	for ( k = 2; k < n; k++ ) {
		trRe += diag[ k ][ 0 ];
		trIm += diag[ k ][ 1 ];
		sRe += SHv[ 2 * k ];
		sIm += SHv[ ( 2 * k ) + 1 ];
	}
	assert.ok( Math.abs( sRe - trRe ) + Math.abs( sIm - trIm ) <= 1e-12, 'eigenvalue sum equals the window trace' );

	// Z * Hout * Z^H reconstructs the input H (Z started as the identity):
	Hv = reinterpret( Hm.data, 0 );
	Zv = reinterpret( Zm.data, 0 );
	scale = maxAbs( Hin );
	err = 0.0;
	for ( i = 0; i < n; i++ ) {
		for ( j = 0; j < n; j++ ) {
			re = 0.0;
			im = 0.0;
			for ( k = 0; k < n; k++ ) {
				for ( l = 0; l < n; l++ ) {
					// Z(i,k) * H(k,l) * conj(Z(j,l))
					a = ( Zv[ 2 * ( i + ( k * n ) ) ] * Hv[ 2 * ( k + ( l * n ) ) ] ) - ( Zv[ ( 2 * ( i + ( k * n ) ) ) + 1 ] * Hv[ ( 2 * ( k + ( l * n ) ) ) + 1 ] );
					b = ( Zv[ 2 * ( i + ( k * n ) ) ] * Hv[ ( 2 * ( k + ( l * n ) ) ) + 1 ] ) + ( Zv[ ( 2 * ( i + ( k * n ) ) ) + 1 ] * Hv[ 2 * ( k + ( l * n ) ) ] );
					re += ( a * Zv[ 2 * ( j + ( l * n ) ) ] ) + ( b * Zv[ ( 2 * ( j + ( l * n ) ) ) + 1 ] );
					im += ( b * Zv[ 2 * ( j + ( l * n ) ) ] ) - ( a * Zv[ ( 2 * ( j + ( l * n ) ) ) + 1 ] );
				}
			}
			err = Math.max( err, Math.abs( re - Hin[ 2 * ( i + ( j * n ) ) ] ), Math.abs( im - Hin[ ( 2 * ( i + ( j * n ) ) ) + 1 ] ) );
		}
	}
	assert.ok( err / scale <= 1e-13, 'Z*H*Z^H reconstructs H (err ' + err + ')' );

	// The output H is upper Hessenberg:
	for ( j = 0; j < n; j++ ) {
		for ( i = j + 2; i < n; i++ ) {
			assert.equal( Hv[ 2 * ( i + ( j * n ) ) ], 0.0, 'H(' + i + ',' + j + ') re' );
			assert.equal( Hv[ ( 2 * ( i + ( j * n ) ) ) + 1 ], 0.0, 'H(' + i + ',' + j + ') im' );
		}
	}
});


// AGGRESSIVE EARLY DEFLATION BY PROPERTY //

/**
* Runs `fcn` on a random upper Hessenberg N-by-N matrix (active block KTOP..KBOT delimited by zero subdiagonals) with WANTT, WANTZ, Z = I, ILOZ = 0, IHIZ = N-1, workspaces exactly JW-by-JW (NH = JW) and poisoned with NaN, and SH poisoned with NaN; then checks the result by property.
*
* Checks: SH written exactly at KWTOP..KBOT (0-based); Z unitary and Z * Hout * Z^H = Hin; Hout upper Hessenberg; the NS undeflated shifts are the eigenvalues of the leading NS-by-NS block of the window (trace and trace of the square); the ND deflated eigenvalues are the diagonal of the decoupled, upper triangular trailing part of the window.
*
* @private
* @param {Function} fcn - routine (strided)
* @param {PositiveInteger} N - order
* @param {NonNegativeInteger} ktop - top of the active block (0-based)
* @param {NonNegativeInteger} kbot - bottom of the active block (0-based)
* @param {PositiveInteger} nw - deflation window size
* @param {PositiveInteger} seed - LCG seed
* @param {Array} tiny - rows i (0-based) whose subdiagonal H(i,i-1) is set to 1e-18 (so that eigenvalues deflate)
* @param {string} msg - message prefix
* @returns {Object} `ns`, `nd`
*/
function aedCheck( fcn, N, ktop, kbot, nw, seed, tiny, msg ) {
	const jw = Math.min( nw, kbot - ktop + 1 );
	const kwtop = kbot - jw + 1;
	const H0 = new Float64Array( 2 * N * N );
	const Hc = new Complex128Array( N * N );
	const Zc = new Complex128Array( N * N );
	const SHc = new Complex128Array( N );
	const Vc = new Complex128Array( jw * jw );
	const Tc = new Complex128Array( jw * jw );
	const WVc = new Complex128Array( N * jw );
	const Wc = new Complex128Array( ( 4 * N * N ) + 10000 );
	const ns = new Int32Array( 1 );
	const nd = new Int32Array( 1 );
	const H = reinterpret( Hc, 0 );
	const Z = reinterpret( Zc, 0 );
	const SH = reinterpret( SHc, 0 );
	let anorm;
	let maxr;
	let tr2r;
	let tr2i;
	let trr;
	let tri;
	let pr;
	let pi;
	let ar;
	let ai;
	let br;
	let bi;
	let d0;
	let i;
	let j;
	let k;
	let l;

	function ix( r, c ) {
		return 2 * ( r + ( c * N ) );
	}

	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			for ( k = 0; k < 2; k++ ) {
				seed = ( ( seed * 1103515245 ) + 12345 ) % 2147483648;
				H0[ ix( i, j ) + k ] = ( seed / 2147483648 ) - 0.5;
			}
		}
	}
	if ( ktop > 0 ) {
		H0[ ix( ktop, ktop - 1 ) ] = 0.0;
		H0[ ix( ktop, ktop - 1 ) + 1 ] = 0.0;
	}
	if ( kbot < N - 1 ) {
		H0[ ix( kbot + 1, kbot ) ] = 0.0;
		H0[ ix( kbot + 1, kbot ) + 1 ] = 0.0;
	}
	for ( i = 0; i < tiny.length; i++ ) {
		H0[ ix( tiny[ i ], tiny[ i ] - 1 ) ] = 1e-18;
		H0[ ix( tiny[ i ], tiny[ i ] - 1 ) + 1 ] = 0.0;
	}
	H.set( H0 );
	for ( i = 0; i < N; i++ ) {
		Z[ ix( i, i ) ] = 1.0;
	}
	SH.fill( NaN );
	reinterpret( Vc, 0 ).fill( NaN );
	reinterpret( Tc, 0 ).fill( NaN );
	reinterpret( WVc, 0 ).fill( NaN );
	reinterpret( Wc, 0 ).fill( NaN );
	fcn( true, true, N, ktop, kbot, nw, Hc, 1, N, 0, 0, N - 1, Zc, 1, N, 0, ns, nd, SHc, 1, 0, Vc, 1, jw, 0, jw, Tc, 1, jw, 0, N, WVc, 1, N, 0, Wc, 1, 0 ); // eslint-disable-line max-len
	assert.ok( ns[ 0 ] + nd[ 0 ] <= jw, msg + ': ns + nd <= jw' );

	// SH is written at KWTOP..KBOT only:
	for ( i = 0; i < N; i++ ) {
		if ( i >= kwtop && i <= kbot ) {
			assert.ok( Number.isFinite( SH[ 2 * i ] ) && Number.isFinite( SH[ ( 2 * i ) + 1 ] ), msg + ': SH[' + i + '] written' );
		} else {
			assert.ok( Number.isNaN( SH[ 2 * i ] ) && Number.isNaN( SH[ ( 2 * i ) + 1 ] ), msg + ': SH[' + i + '] untouched' );
		}
	}

	// Z^H * Z = I and Z * Hout * Z^H = Hin:
	anorm = 1.0;
	for ( i = 0; i < 2 * N * N; i++ ) {
		anorm = Math.max( anorm, Math.abs( H0[ i ] ) );
	}
	maxr = 0.0;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			pr = ( i === j ) ? -1.0 : 0.0;
			pi = 0.0;
			for ( k = 0; k < N; k++ ) {
				pr += ( Z[ ix( k, i ) ] * Z[ ix( k, j ) ] ) + ( Z[ ix( k, i ) + 1 ] * Z[ ix( k, j ) + 1 ] );
				pi += ( Z[ ix( k, i ) ] * Z[ ix( k, j ) + 1 ] ) - ( Z[ ix( k, i ) + 1 ] * Z[ ix( k, j ) ] );
			}
			maxr = Math.max( maxr, Math.abs( pr ), Math.abs( pi ) );
		}
	}
	assert.ok( maxr <= 1e-13 * N, msg + ': Z unitary (residual ' + maxr + ')' );
	maxr = 0.0;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			// sum_k Z(i,k) * ( sum_l Hout(k,l) * conj( Z(j,l) ) ) - Hin(i,j):
			pr = -H0[ ix( i, j ) ];
			pi = -H0[ ix( i, j ) + 1 ];
			for ( k = 0; k < N; k++ ) {
				ar = 0.0;
				ai = 0.0;
				for ( l = 0; l < N; l++ ) {
					ar += ( H[ ix( k, l ) ] * Z[ ix( j, l ) ] ) + ( H[ ix( k, l ) + 1 ] * Z[ ix( j, l ) + 1 ] );
					ai += ( H[ ix( k, l ) + 1 ] * Z[ ix( j, l ) ] ) - ( H[ ix( k, l ) ] * Z[ ix( j, l ) + 1 ] );
				}
				pr += ( Z[ ix( i, k ) ] * ar ) - ( Z[ ix( i, k ) + 1 ] * ai );
				pi += ( Z[ ix( i, k ) ] * ai ) + ( Z[ ix( i, k ) + 1 ] * ar );
			}
			maxr = Math.max( maxr, Math.abs( pr ), Math.abs( pi ) );
		}
	}
	assert.ok( maxr <= 1e-13 * N * anorm, msg + ': Z * H * Z^H = H0 (residual ' + maxr + ')' );

	// Hout is upper Hessenberg:
	for ( j = 0; j < N; j++ ) {
		for ( i = j + 2; i < N; i++ ) {
			assert.ok( H[ ix( i, j ) ] === 0.0 && H[ ix( i, j ) + 1 ] === 0.0, msg + ': H(' + i + ',' + j + ') = 0' );
		}
	}

	// The undeflated shifts are the eigenvalues of the leading NS-by-NS block of the window:
	if ( ns[ 0 ] > 0 ) {
		trr = 0.0;
		tri = 0.0;
		tr2r = 0.0;
		tr2i = 0.0;
		for ( i = kwtop; i < kwtop + ns[ 0 ]; i++ ) {
			trr += H[ ix( i, i ) ] - SH[ 2 * i ];
			tri += H[ ix( i, i ) + 1 ] - SH[ ( 2 * i ) + 1 ];
			tr2r -= ( SH[ 2 * i ] * SH[ 2 * i ] ) - ( SH[ ( 2 * i ) + 1 ] * SH[ ( 2 * i ) + 1 ] );
			tr2i -= 2.0 * SH[ 2 * i ] * SH[ ( 2 * i ) + 1 ];
			for ( k = kwtop; k < kwtop + ns[ 0 ]; k++ ) {
				ar = H[ ix( i, k ) ];
				ai = H[ ix( i, k ) + 1 ];
				br = H[ ix( k, i ) ];
				bi = H[ ix( k, i ) + 1 ];
				tr2r += ( ar * br ) - ( ai * bi );
				tr2i += ( ar * bi ) + ( ai * br );
			}
		}
		assert.ok( Math.max( Math.abs( trr ), Math.abs( tri ) ) <= 1e-11 * N, msg + ': sum of the shifts = trace' );
		assert.ok( Math.max( Math.abs( tr2r ), Math.abs( tr2i ) ) <= 1e-11 * N, msg + ': sum of the squared shifts = trace of the square' );
	}

	// The deflated eigenvalues are the diagonal of the decoupled, upper triangular trailing part of the window:
	d0 = kbot - nd[ 0 ] + 1;
	for ( i = d0; i <= kbot; i++ ) {
		if ( i > ktop ) {
			assert.ok( H[ ix( i, i - 1 ) ] === 0.0 && H[ ix( i, i - 1 ) + 1 ] === 0.0, msg + ': H(' + i + ',' + ( i - 1 ) + ') = 0' );
		}
		assert.ok( SH[ 2 * i ] === H[ ix( i, i ) ] && SH[ ( 2 * i ) + 1 ] === H[ ix( i, i ) + 1 ], msg + ': deflated SH[' + i + '] = H(i,i)' );
	}
	return {
		'ns': ns[ 0 ],
		'nd': nd[ 0 ]
	};
}

test( 'zlaqr3: windows inside the active block, tight NaN-poisoned workspaces: SH at KWTOP..KBOT, Z * H * Z^H = H0, undeflated shifts and deflated eigenvalues by property', function t() {
	let r;
	r = aedCheck( zlaqr3, 12, 1, 9, 5, 3, [], 'nw=5' );
	assert.strictEqual( r.ns, 5, 'nw=5: ns = jw' );
	r = aedCheck( zlaqr3, 12, 0, 10, 4, 17, [], 'nw=4' );
	assert.strictEqual( r.ns, 4, 'nw=4: ns = jw' );
	aedCheck( zlaqr3, 10, 2, 8, 7, 29, [], 'kwtop = ktop' );

	// Tiny subdiagonals in the window: some eigenvalues deflate and ZGEHRD/ZUNMHR re-reduce the NS >= 3 undeflated ones:
	r = aedCheck( zlaqr3, 12, 1, 10, 6, 3, [ 10, 8 ], 'partial nw=6' );
	assert.ok( r.ns >= 3 && r.nd > 0, 'partial nw=6: ns >= 3, nd > 0' );
	r = aedCheck( zlaqr3, 16, 1, 14, 10, 9, [ 14, 12 ], 'partial nw=10' );
	assert.ok( r.ns >= 3 && r.nd > 0, 'partial nw=10: ns >= 3, nd > 0' );

	// A window wider than NMIN = 75 (ZLAQR4); its Schur vectors expose deflatable eigenvalues (corrupted Schur vectors leave ND = 0):
	r = aedCheck( zlaqr3, 90, 2, 87, 80, 41, [], 'nw=80' );
	assert.ok( r.ns > 2 && r.nd > 0, 'nw=80: ns > 2, nd > 0' );
});
