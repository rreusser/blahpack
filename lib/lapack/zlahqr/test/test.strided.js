// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlahqr from './../lib/strided.js';

// FIXTURES //

import n_eq_0 from './fixtures/n_eq_0.json' with { type: 'json' };
import n_eq_1 from './fixtures/n_eq_1.json' with { type: 'json' };
import _4x4_schur_with_z from './fixtures/4x4_schur_with_z.json' with { type: 'json' };
import _4x4_schur_no_z from './fixtures/4x4_schur_no_z.json' with { type: 'json' };
import _4x4_eig_only from './fixtures/4x4_eig_only.json' with { type: 'json' };
import already_triangular from './fixtures/already_triangular.json' with { type: 'json' };
import partial_active_block from './fixtures/partial_active_block.json' with { type: 'json' };
import _6x6_full from './fixtures/6x6_full.json' with { type: 'json' };
import wilkinson_sign_tie from './fixtures/wilkinson_sign_tie.json' with { type: 'json' };
import sweep_starts_below_l from './fixtures/sweep_starts_below_l.json' with { type: 'json' };
import sqrt_signed_zero from './fixtures/sqrt_signed_zero.json' with { type: 'json' };
import mixed_real_complex_shift from './fixtures/mixed_real_complex_shift.json' with { type: 'json' };
import one_minus_t1_signed_zero from './fixtures/one_minus_t1_signed_zero.json' with { type: 'json' };
import exceptional_shifts from './fixtures/exceptional_shifts.json' with { type: 'json' };
import zlarfg_alphr_signed_zero from './fixtures/zlarfg_alphr_signed_zero.json' with { type: 'json' };
import complex_subdiagonal_4x4 from './fixtures/complex_subdiagonal_4x4.json' with { type: 'json' };
import deflation_tie_3x3 from './fixtures/deflation_tie_3x3.json' with { type: 'json' };
import deflation_near_tie_a from './fixtures/deflation_near_tie_a.json' with { type: 'json' };
import deflation_near_tie_b from './fixtures/deflation_near_tie_b.json' with { type: 'json' };
import deflation_near_tie_c from './fixtures/deflation_near_tie_c.json' with { type: 'json' };
import { EXACT_ONLY } from '../../../../test/harness/exact.js';

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
}

/**
* Asserts that two arrays agree bit for bit (signed zeros included).
*
* @private
* @param {Array} actual - actual values
* @param {Array} expected - expected values
* @param {string} msg - assertion message prefix
*/
function assertBitExact( actual, expected, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Object.is( actual[ i ], expected[ i ] ), msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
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

/**
* Verify Z * T * Z^H = A_orig to machine precision.
*
* @private
* @param {Float64Array} Hv - interleaved T (Schur form)
* @param {Float64Array} Zv - interleaved Z (Schur vectors)
* @param {Float64Array} Aorig - interleaved original A
* @param {integer} n - matrix order
* @param {number} tol - tolerance
* @param {string} msg - assertion message prefix
*/
function assertSchurReconstruction( Hv, Zv, Aorig, n, tol, msg ) {
	let maxErr = 0;
	let sum, orig, err, zikr, ziki, tklr, tkli, zjlr, zjli, pr, pi, i, j, k, l;

	for ( i = 0; i < n; i++ ) {
		for ( j = 0; j < n; j++ ) {
			sum = [ 0.0, 0.0 ];
			for ( k = 0; k < n; k++ ) {
				for ( l = 0; l < n; l++ ) {
					// Z(i,k) * T(k,l) * conj(Z(j,l))
					zikr = Zv[ ( i + k * n ) * 2 ];
					ziki = Zv[ ( i + k * n ) * 2 + 1 ];
					tklr = Hv[ ( k + l * n ) * 2 ];
					tkli = Hv[ ( k + l * n ) * 2 + 1 ];
					// conj(Z(j,l))
					zjlr = Zv[ ( j + l * n ) * 2 ];
					zjli = -Zv[ ( j + l * n ) * 2 + 1 ];
					// Z(i,k) * T(k,l)
					pr = zikr * tklr - ziki * tkli;
					pi = zikr * tkli + ziki * tklr;
					// * conj(Z(j,l))
					sum[ 0 ] += pr * zjlr - pi * zjli;
					sum[ 1 ] += pr * zjli + pi * zjlr;
				}
			}
			orig = [ Aorig[ ( i + j * n ) * 2 ], Aorig[ ( i + j * n ) * 2 + 1 ] ];
			err = Math.sqrt( ( sum[ 0 ] - orig[ 0 ] ) * ( sum[ 0 ] - orig[ 0 ] ) + ( sum[ 1 ] - orig[ 1 ] ) * ( sum[ 1 ] - orig[ 1 ] ) );
			maxErr = Math.max( maxErr, err );
		}
	}
	assert.ok( maxErr <= tol, msg + ': max reconstruction error ' + maxErr.toExponential( 3 ) + ' exceeds tolerance ' + tol );
}

/**
* Verify that H is upper triangular (subdiag elements are real and zero below active block).
*
* @private
* @param {Float64Array} Hv - interleaved Schur form
* @param {integer} n - matrix order
* @param {number} tol - tolerance for zero checks
* @param {string} msg - assertion message prefix
*/
function assertUpperTriangular( Hv, n, tol, msg ) {
	let i, j, re, im;
	for ( j = 0; j < n; j++ ) {
		for ( i = j + 2; i < n; i++ ) {
			re = Hv[ ( i + j * n ) * 2 ];
			im = Hv[ ( i + j * n ) * 2 + 1 ];
			assert.ok( Math.abs( re ) + Math.abs( im ) <= tol, msg + ': H(' + i + ',' + j + ') should be zero, got ' + re + '+' + im + 'i' );
		}
	}
}

// TESTS //

test( 'zlahqr: main export is a function', function t() {
	assert.strictEqual( typeof zlahqr, 'function' );
});

test( 'zlahqr: n_eq_0', function t() {
	const tc = n_eq_0;
	const H = new Complex128Array( 0 );
	const Z = new Complex128Array( 0 );
	const W = new Complex128Array( 0 );

	const info = zlahqr( true, false, 0, 0, -1,
		H, 1, 0, 0,
		W, 1, 0,
		0, -1,
		Z, 1, 0, 0
	);
	assert.equal( info, tc.info );
});

test( 'zlahqr: n_eq_1', function t() {
	const tc = n_eq_1;
	const n = 1;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const W = new Complex128Array( n );

	mset( Hm, n, 0, 0, 3.0, 2.0 );
	mset( Zm, n, 0, 0, 1.0, 0.0 );

	const info = zlahqr( true, true, n, 0, 0,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		W, 1, 0,
		0, 0,
		Zm.data, Zm.s1, Zm.s2, Zm.offset
	);
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( W, 0 ) ), tc.w, 1e-13, 'w' );
	assertArrayClose( getFlat( Hm ), tc.H, 1e-13, 'H' );
});

test( 'zlahqr: 4x4 Schur form with Z', function t() {
	const tc = _4x4_schur_with_z;
	const n = 4;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const W = new Complex128Array( n );
	let i;

	mset( Hm, n, 0, 0, 4.0, 1.0 );
	mset( Hm, n, 0, 1, 2.0, -1.0 );
	mset( Hm, n, 0, 2, 1.0, 0.5 );
	mset( Hm, n, 0, 3, 0.5, 0.0 );
	mset( Hm, n, 1, 0, 1.0, 0.0 );
	mset( Hm, n, 1, 1, 3.0, -0.5 );
	mset( Hm, n, 1, 2, 1.5, 1.0 );
	mset( Hm, n, 1, 3, 1.0, -0.5 );
	mset( Hm, n, 2, 1, 0.5, 0.25 );
	mset( Hm, n, 2, 2, 2.0, 0.0 );
	mset( Hm, n, 2, 3, 2.0, 1.0 );
	mset( Hm, n, 3, 2, 0.25, -0.1 );
	mset( Hm, n, 3, 3, 1.0, 0.5 );

	const Aorig = new Float64Array( reinterpret( Hm.data, 0 ) );

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	const info = zlahqr( true, true, n, 0, 3,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		W, 1, 0,
		0, 3,
		Zm.data, Zm.s1, Zm.s2, Zm.offset
	);
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( W, 0 ) ), tc.w, 1e-12, 'w' );
	assertUpperTriangular( reinterpret( Hm.data, 0 ), n, 1e-12, 'H triangularity' );
	assertSchurReconstruction( reinterpret( Hm.data, 0 ), reinterpret( Zm.data, 0 ), Aorig, n, 1e-12, 'ZTZh=A' );
});

test( 'zlahqr: 4x4 Schur form, no Z', function t() {
	const tc = _4x4_schur_no_z;
	const n = 4;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const W = new Complex128Array( n );

	mset( Hm, n, 0, 0, 4.0, 1.0 );
	mset( Hm, n, 0, 1, 2.0, -1.0 );
	mset( Hm, n, 0, 2, 1.0, 0.5 );
	mset( Hm, n, 0, 3, 0.5, 0.0 );
	mset( Hm, n, 1, 0, 1.0, 0.0 );
	mset( Hm, n, 1, 1, 3.0, -0.5 );
	mset( Hm, n, 1, 2, 1.5, 1.0 );
	mset( Hm, n, 1, 3, 1.0, -0.5 );
	mset( Hm, n, 2, 1, 0.5, 0.25 );
	mset( Hm, n, 2, 2, 2.0, 0.0 );
	mset( Hm, n, 2, 3, 2.0, 1.0 );
	mset( Hm, n, 3, 2, 0.25, -0.1 );
	mset( Hm, n, 3, 3, 1.0, 0.5 );

	const info = zlahqr( true, false, n, 0, 3,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		W, 1, 0,
		0, 3,
		Zm.data, Zm.s1, Zm.s2, Zm.offset
	);
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( W, 0 ) ), tc.w, 1e-12, 'w' );
	assertUpperTriangular( reinterpret( Hm.data, 0 ), n, 1e-12, 'H triangularity' );
});

test( 'zlahqr: 4x4 eigenvalues only', function t() {
	const tc = _4x4_eig_only;
	const n = 4;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const W = new Complex128Array( n );

	mset( Hm, n, 0, 0, 4.0, 1.0 );
	mset( Hm, n, 0, 1, 2.0, -1.0 );
	mset( Hm, n, 0, 2, 1.0, 0.5 );
	mset( Hm, n, 0, 3, 0.5, 0.0 );
	mset( Hm, n, 1, 0, 1.0, 0.0 );
	mset( Hm, n, 1, 1, 3.0, -0.5 );
	mset( Hm, n, 1, 2, 1.5, 1.0 );
	mset( Hm, n, 1, 3, 1.0, -0.5 );
	mset( Hm, n, 2, 1, 0.5, 0.25 );
	mset( Hm, n, 2, 2, 2.0, 0.0 );
	mset( Hm, n, 2, 3, 2.0, 1.0 );
	mset( Hm, n, 3, 2, 0.25, -0.1 );
	mset( Hm, n, 3, 3, 1.0, 0.5 );

	const info = zlahqr( false, false, n, 0, 3,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		W, 1, 0,
		0, 3,
		Zm.data, Zm.s1, Zm.s2, Zm.offset
	);
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( W, 0 ) ), tc.w, 1e-12, 'w' );
});

test( 'zlahqr: already triangular', function t() {
	const tc = already_triangular;
	const n = 3;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const W = new Complex128Array( n );
	let i;

	mset( Hm, n, 0, 0, 5.0, 1.0 );
	mset( Hm, n, 0, 1, 2.0, 0.0 );
	mset( Hm, n, 0, 2, 1.0, -1.0 );
	mset( Hm, n, 1, 1, 3.0, -2.0 );
	mset( Hm, n, 1, 2, 0.5, 0.5 );
	mset( Hm, n, 2, 2, 1.0, 4.0 );

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	const info = zlahqr( true, true, n, 0, 2,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		W, 1, 0,
		0, 2,
		Zm.data, Zm.s1, Zm.s2, Zm.offset
	);
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( W, 0 ) ), tc.w, 1e-13, 'w' );
	assertArrayClose( getFlat( Hm ), tc.H, 1e-13, 'H' );
});

test( 'zlahqr: partial active block', function t() {
	const tc = partial_active_block;
	const n = 4;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const W = new Complex128Array( n );
	let i;

	mset( Hm, n, 0, 0, 10.0, 0.0 );
	mset( Hm, n, 0, 1, 1.0, 0.5 );
	mset( Hm, n, 0, 2, 0.5, -0.5 );
	mset( Hm, n, 0, 3, 0.25, 0.0 );
	mset( Hm, n, 1, 1, 4.0, 1.0 );
	mset( Hm, n, 1, 2, 2.0, -1.0 );
	mset( Hm, n, 1, 3, 1.0, 0.5 );
	mset( Hm, n, 2, 1, 1.0, 0.0 );
	mset( Hm, n, 2, 2, 3.0, -0.5 );
	mset( Hm, n, 2, 3, 1.5, 1.0 );
	mset( Hm, n, 3, 2, 0.5, 0.25 );
	mset( Hm, n, 3, 3, 2.0, 0.0 );

	const Aorig = new Float64Array( reinterpret( Hm.data, 0 ) );

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	const info = zlahqr( true, true, n, 1, 3,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		W, 1, 0,
		0, 3,
		Zm.data, Zm.s1, Zm.s2, Zm.offset
	);
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( W, 0 ) ), tc.w, 1e-12, 'w' );
	assertUpperTriangular( reinterpret( Hm.data, 0 ), n, 1e-12, 'H triangularity' );
	assertSchurReconstruction( reinterpret( Hm.data, 0 ), reinterpret( Zm.data, 0 ), Aorig, n, 1e-12, 'ZTZh=A' );
});

test( 'zlahqr: 6x6 full', function t() {
	const tc = _6x6_full;
	const n = 6;
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const W = new Complex128Array( n );
	let i;

	mset( Hm, n, 0, 0, 6.0, 1.0 );
	mset( Hm, n, 0, 1, 1.0, -0.5 );
	mset( Hm, n, 0, 2, 0.5, 0.0 );
	mset( Hm, n, 0, 3, 0.25, 0.1 );
	mset( Hm, n, 0, 4, 0.1, 0.0 );
	mset( Hm, n, 0, 5, 0.05, -0.05 );
	mset( Hm, n, 1, 0, 1.0, 0.0 );
	mset( Hm, n, 1, 1, 5.0, -1.0 );
	mset( Hm, n, 1, 2, 1.0, 0.5 );
	mset( Hm, n, 1, 3, 0.5, 0.0 );
	mset( Hm, n, 1, 4, 0.25, -0.1 );
	mset( Hm, n, 1, 5, 0.1, 0.0 );
	mset( Hm, n, 2, 1, 0.8, 0.2 );
	mset( Hm, n, 2, 2, 4.0, 0.5 );
	mset( Hm, n, 2, 3, 1.0, -0.5 );
	mset( Hm, n, 2, 4, 0.5, 0.0 );
	mset( Hm, n, 2, 5, 0.25, 0.1 );
	mset( Hm, n, 3, 2, 0.6, -0.1 );
	mset( Hm, n, 3, 3, 3.0, -0.5 );
	mset( Hm, n, 3, 4, 1.0, 0.5 );
	mset( Hm, n, 3, 5, 0.5, 0.0 );
	mset( Hm, n, 4, 3, 0.4, 0.15 );
	mset( Hm, n, 4, 4, 2.0, 0.0 );
	mset( Hm, n, 4, 5, 1.0, -0.5 );
	mset( Hm, n, 5, 4, 0.2, -0.1 );
	mset( Hm, n, 5, 5, 1.0, 1.0 );

	const Aorig = new Float64Array( reinterpret( Hm.data, 0 ) );

	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}

	const info = zlahqr( true, true, n, 0, 5,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		W, 1, 0,
		0, 5,
		Zm.data, Zm.s1, Zm.s2, Zm.offset
	);
	assert.equal( info, tc.info );
	assertArrayClose( Array.from( reinterpret( W, 0 ) ), tc.w, 1e-10, 'w' );
	assertUpperTriangular( reinterpret( Hm.data, 0 ), n, 1e-10, 'H triangularity' );
	assertSchurReconstruction( reinterpret( Hm.data, 0 ), reinterpret( Zm.data, 0 ), Aorig, n, 1e-10, 'ZTZh=A' );
	assertBitExact( Array.from( reinterpret( W, 0 ) ), tc.w, 'w bits' );
	assertBitExact( getFlat( Hm ), tc.H, 'H bits' );
	assertBitExact( getFlat( Zm ), tc.Z, 'Z bits' );
});

/**
* Runs zlahqr with WANTT and WANTZ on an N-by-N matrix given as entries and compares with a fixture bit for bit.
*
* @private
* @param {Object} tc - fixture
* @param {integer} n - order
* @param {Array} entries - [ i, j, re, im ] (zero-based)
*/
function runAndCompare( tc, n, entries ) {
	const Hm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const W = new Complex128Array( n );
	let Aorig;
	let info;
	let i;
	for ( i = 0; i < entries.length; i++ ) {
		mset( Hm, n, entries[ i ][ 0 ], entries[ i ][ 1 ], entries[ i ][ 2 ], entries[ i ][ 3 ] );
	}
	for ( i = 0; i < n; i++ ) {
		mset( Zm, n, i, i, 1.0, 0.0 );
	}
	Aorig = new Float64Array( reinterpret( Hm.data, 0 ) );
	info = zlahqr( true, true, n, 0, n - 1, Hm.data, Hm.s1, Hm.s2, Hm.offset, W, 1, 0, 0, n - 1, Zm.data, Zm.s1, Zm.s2, Zm.offset );
	assert.equal( info, tc.info );
	assertBitExact( Array.from( reinterpret( W, 0 ) ), tc.w, 'w bits' );
	assertBitExact( getFlat( Hm ), tc.H, 'H bits' );
	assertBitExact( getFlat( Zm ), tc.Z, 'Z bits' );
	if ( tc.info === 0 ) {
		assertSchurReconstruction( reinterpret( Hm.data, 0 ), reinterpret( Zm.data, 0 ), Aorig, n, 1e-13, 'ZTZh=A' );
	}
}

test( 'zlahqr: Wilkinson shift whose sign test is exactly zero keeps the sign of Y', function t() {
	// X = 1, U = 2i, Y = i*sqrt(3): Re(conj(X/SX)*Y) = 0, so the reference does not negate Y
	runAndCompare( wilkinson_sign_tie, 2, [
		[ 0, 0, 2.0, 0.0 ],
		[ 0, 1, -4.0, 0.0 ],
		[ 1, 0, 1.0, 0.0 ],
		[ 1, 1, 0.0, 0.0 ]
	] );
});

test( 'zlahqr: a tiny H(3,2)*H(4,3) starts the QR sweep at M > L with a reflector far from the identity', function t() {
	runAndCompare( sweep_starts_below_l, 4, [
		[ 0, 0, 100.0, 0.0 ],
		[ 0, 1, 1.0, 0.5 ],
		[ 0, 2, 0.5, 0.0 ],
		[ 0, 3, 0.3, 0.1 ],
		[ 1, 0, 1.0, 0.0 ],
		[ 1, 1, 100.1, 0.2 ],
		[ 1, 2, 1.0, 0.0 ],
		[ 1, 3, 0.2, 0.0 ],
		[ 2, 1, 3.0e-14, 0.0 ],
		[ 2, 2, 100.2, -0.1 ],
		[ 2, 3, 1.0, 0.3 ],
		[ 3, 2, 1.0, 0.0 ],
		[ 3, 3, 100.3, 0.1 ]
	] );
});

test( 'zlahqr: SQRT of a negative real H(I-1,I) with a -0 imaginary part follows the sign of the zero (ticket 0149)', function t() {
	// SQRT( ( -3, -0 ) ) = ( 0, -sqrt(3) ) in gfortran, not ( 0, +sqrt(3) )
	runAndCompare( sqrt_signed_zero, 2, [
		[ 0, 0, 0.0, -0.0 ],
		[ 0, 1, -3.0, -0.0 ],
		[ 1, 0, -2.0, 0.0 ],
		[ 1, 1, 0.0, -0.0 ]
	] );
});

// Componentwise, the signed zeros reach the shift's SQRT and give another valid shift: reference-exact mode only.
test( 'zlahqr: real-times-complex and real-plus-complex in the shift keep gfortran\'s signed zeros (ticket 0152)', { 'skip': EXACT_ONLY }, function t() {
	// X = HALF*( H(I-1,I-1)-T ) is ( x*HALF - y*0, x*0 + y*HALF ), T = S + H(I,I) is ( s + x, 0 + y ), Y = S*SQRT( ... ) likewise
	runAndCompare( mixed_real_complex_shift, 2, [
		[ 0, 0, 1.0, -0.0 ],
		[ 0, 1, -1.0, -0.0 ],
		[ 1, 0, 1.0, 0.0 ],
		[ 1, 1, 0.0, 0.0 ]
	] );
});

test( 'zlahqr: TEMP = ONE - T1 with T1 = ( 0, +0 ) has imaginary part +0, not -0 (ticket 0152)', function t() {
	// V(2) underflows at a sweep starting at M > L, so ZLARFG returns T1 = 0; the iteration stalls and INFO = 3
	runAndCompare( one_minus_t1_signed_zero, 3, [
		[ 0, 0, -2.0e299, 0.0 ],
		[ 0, 1, -2.0e299, 0.0 ],
		[ 0, 2, -2.0e299, 0.0 ],
		[ 1, 0, 5.0e299, 0.0 ],
		[ 1, 1, 1.0e300, 0.0 ],
		[ 1, 2, -1.0e300, 0.0 ],
		[ 2, 1, 1.0e-290, -0.0 ],
		[ 2, 2, 0.0, 0.0 ]
	] );
});

test( 'zlahqr: both exceptional shifts take the imaginary part of H(L,L) (KDEFL = 10) and H(I,I) (KDEFL = 20)', function t() {
	// Takes 20 iterations without deflating; by then the diagonal is complex, so T = S + H(.,.) must carry its imaginary part
	runAndCompare( exceptional_shifts, 3, [
		[ 0, 0, 1.0, 0.0 ],
		[ 0, 1, -1.0, 0.0 ],
		[ 0, 2, 1.0, 0.0 ],
		[ 1, 0, -1.0, 0.0 ],
		[ 1, 1, -1.0, 0.0 ],
		[ 1, 2, -1.0, 0.0 ],
		[ 2, 1, 2.0, 0.0 ],
		[ 2, 2, 0.0, 0.0 ]
	] );
});

// T2*H(K+1,J) and the complex-by-real divisions are componentwise outside the reference-exact mode, so one zero of H changes sign: the bits are checked in the reference-exact mode only (ticket 0152).
test( 'zlahqr: a first reflector with ALPHA = ( -0, 0 ) follows the sign bit of its real part in ZLARFG (ticket 0153)', { 'skip': EXACT_ONLY }, function t() {
	// ZLARFG's BETA = -SIGN( DLAPY3( ALPHR, ALPHI, XNORM ), ALPHR ) is positive for ALPHR = -0, so V(2) = +0.5, not -0.5
	runAndCompare( zlarfg_alphr_signed_zero, 3, [
		[ 0, 0, -0.0, -0.0 ],
		[ 0, 1, 3.0, -0.0 ],
		[ 1, 0, 2.0, -0.0 ],
		[ 1, 1, -1.0, 0.0 ],
		[ 1, 2, -0.0, 0.0 ],
		[ 2, 1, 0.5, -0.0 ]
	] );
});

test( 'zlahqr: a tiny-norm Hessenberg matrix keeps a finite Schur form; |H(i,i-1)| does not underflow (ticket 0026)', function t() { // eslint-disable-line max-len
	const scales = [ 1e-150, 1e-200, 1e-250 ];
	const N = 5;
	let Hv0, H0, H, W0, W, Z, Hv, Zv, Wv, W0v, d, dmin, info, sc, s, i, j, seed;
	seed = 54321;
	Hv0 = new Float64Array( 2 * N * N );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			seed = ( seed * 16807 ) % 2147483647;
			Hv0[ 2 * ( i + ( j * N ) ) ] = ( seed / 2147483647 ) - 0.5;
			seed = ( seed * 16807 ) % 2147483647;
			Hv0[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = ( seed / 2147483647 ) - 0.5;
		}
	}
	H0 = new Complex128Array( Hv0 );
	W0 = new Complex128Array( N );
	info = zlahqr( false, false, N, 0, N - 1, H0, 1, N, 0, W0, 1, 0, 0, N - 1, new Complex128Array( 1 ), 1, 1, 0 );
	assert.equal( info, 0, 'unit-scale info' );
	W0v = reinterpret( W0, 0 );

	for ( s = 0; s < scales.length; s++ ) {
		sc = scales[ s ];
		H = new Complex128Array( Hv0.map( function scale( v ) {
			return v * sc;
		}) );
		W = new Complex128Array( N );
		Z = new Complex128Array( N * N );
		for ( i = 0; i < N; i++ ) {
			reinterpret( Z, 0 )[ 2 * ( i + ( i * N ) ) ] = 1.0;
		}
		info = zlahqr( true, true, N, 0, N - 1, H, 1, N, 0, W, 1, 0, 0, N - 1, Z, 1, N, 0 );
		assert.equal( info, 0, 'info at scale ' + sc );
		Hv = reinterpret( H, 0 );
		Zv = reinterpret( Z, 0 );
		Wv = reinterpret( W, 0 );
		for ( i = 0; i < Hv.length; i++ ) {
			assert.ok( Number.isFinite( Hv[ i ] ), 'H[' + i + '] finite at scale ' + sc );
			assert.ok( Number.isFinite( Zv[ i ] ), 'Z[' + i + '] finite at scale ' + sc );
		}
		for ( i = 0; i < N; i++ ) {
			dmin = Infinity;
			for ( j = 0; j < N; j++ ) {
				d = Math.abs( ( Wv[ 2 * i ] / sc ) - W0v[ 2 * j ] ) + Math.abs( ( Wv[ ( 2 * i ) + 1 ] / sc ) - W0v[ ( 2 * j ) + 1 ] ); // eslint-disable-line max-len
				dmin = Math.min( dmin, d );
			}
			assert.ok( dmin < 1e-12, 'eigenvalue ' + i + ' at scale ' + sc + ' (' + dmin + ')' );
		}
	}
});

test( 'zlahqr: subdiagonal entries with nonzero real and imaginary parts are rotated onto the real axis as the reference does (ticket 0152)', function t() {
	// SC = H(I,I-1)/CABS1(H(I,I-1)), then SC = DCONJG(SC)/ABS(SC): both parts of every subdiagonal entry set SC's direction
	runAndCompare( complex_subdiagonal_4x4, 4, [
		[ 0, 0, 2.0, 1.0 ], [ 0, 1, -1.0, 0.5 ], [ 0, 2, 0.25, -2.0 ], [ 0, 3, 1.5, 0.75 ],
		[ 1, 0, 1.0, 0.5 ], [ 1, 1, -3.0, 2.0 ], [ 1, 2, 1.0, 1.0 ], [ 1, 3, -0.5, 2.5 ],
		[ 2, 1, -0.75, 2.0 ], [ 2, 2, 0.5, -1.0 ], [ 2, 3, 2.0, -0.25 ],
		[ 3, 2, 0.25, -1.5 ], [ 3, 3, -1.0, -2.0 ]
	] );
});

test( 'zlahqr: H(3,2) = H(2,3) = ULP and H(2,2) - H(3,3) = ULP: the Ahues-Tisseur deflation test holds with equality, so H(3,2) is deflated at once', function t() {
	const EPS = Math.pow( 2.0, -52 );
	runAndCompare( deflation_tie_3x3, 3, [
		[ 0, 0, 4.0, 0.0 ],
		[ 0, 1, 3.0, 0.0 ],
		[ 0, 2, 2.0, 0.0 ],
		[ 1, 0, 1.0, 0.0 ],
		[ 1, 1, 1.0 + EPS, 0.0 ],
		[ 1, 2, EPS, 0.0 ],
		[ 2, 1, EPS, 0.0 ],
		[ 2, 2, 1.0, 0.0 ]
	] );
});

test( 'zlahqr: H(3,2) misses the Ahues-Tisseur deflation test by a rounding (A)', function t() {
	const EPS = Math.pow( 2.0, -52 );
	runAndCompare( deflation_near_tie_a, 4, [
		[ 0, 0, 8.0, 0.0 ],
		[ 0, 1, 8.0, 0.0 ],
		[ 0, 2, 8.0, 0.0 ],
		[ 0, 3, 0.25, 0.0 ],
		[ 1, 0, 1.5, 0.0 ],
		[ 1, 1, 1.5, 0.0 ],
		[ 1, 2, 4.0, 0.0 ],
		[ 2, 1, EPS / 4.0, 0.0 ],
		[ 2, 2, 1.0, 0.0 ],
		[ 2, 3, 4.0, 0.0 ],
		[ 3, 2, 8.0, 0.0 ],
		[ 3, 3, 1.5, 0.0 ]
	] );
});

test( 'zlahqr: H(3,2) passes the Ahues-Tisseur deflation test by a rounding (B)', function t() {
	const EPS = Math.pow( 2.0, -52 );
	runAndCompare( deflation_near_tie_b, 4, [
		[ 0, 0, 1.5, 0.0 ],
		[ 0, 1, 2.0, 0.0 ],
		[ 0, 2, 0.25, 0.0 ],
		[ 0, 3, 1.0, 0.0 ],
		[ 1, 0, 4.0, 0.0 ],
		[ 1, 1, -3.0, 0.0 ],
		[ 1, 2, 1.0, 0.0 ],
		[ 1, 3, EPS, 0.0 ],
		[ 2, 1, 4.0 * EPS, 0.0 ],
		[ 2, 2, 1.0, 0.0 ],
		[ 3, 2, 0.25, 0.0 ],
		[ 3, 3, 2.0, 0.0 ]
	] );
});

test( 'zlahqr: H(3,2) passes the Ahues-Tisseur deflation test by a rounding (C)', function t() {
	const EPS = Math.pow( 2.0, -52 );
	runAndCompare( deflation_near_tie_c, 4, [
		[ 0, 0, 0.25, 0.0 ],
		[ 0, 1, 0.25, 0.0 ],
		[ 0, 2, 1.5, 0.0 ],
		[ 0, 3, 0.25, 0.0 ],
		[ 1, 0, 8.0, 0.0 ],
		[ 1, 1, 2.0 + ( 4.0 * EPS ), 0.0 ],
		[ 1, 2, 2.0 * EPS, 0.0 ],
		[ 2, 1, 4.0 * EPS, 0.0 ],
		[ 2, 2, 2.0, 0.0 ],
		[ 2, 3, 0.25, 0.0 ],
		[ 3, 2, 0.25, 0.0 ],
		[ 3, 3, 4.0, 0.0 ]
	] );
});

test( 'zlahqr: making complex subdiagonals real scales only rows iloz..ihiz of Z', () => {
	// 4x4 Hessenberg H with complex subdiagonals; Z = I stored with leading dimension 5, so row 5 is padding holding a sentinel.
	const n = 4;
	const ldz = n + 1;
	const H = new Complex128Array( n * n );
	const Hv = reinterpret( H, 0 );
	const Z = new Complex128Array( ldz * n );
	const Zv = reinterpret( Z, 0 );
	const W = new Complex128Array( n );
	let i;
	let j;
	for ( j = 0; j < n; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, n - 1 ); i++ ) {
			Hv[ 2 * ( i + ( j * n ) ) ] = 1.0 + i + ( 2 * j );
			Hv[ ( 2 * ( i + ( j * n ) ) ) + 1 ] = ( i > j ) ? 0.5 * ( j + 1 ) : 0.25 * ( i - j );
		}
	}
	for ( j = 0; j < n; j++ ) {
		Zv[ 2 * ( j + ( j * ldz ) ) ] = 1.0;
		Zv[ 2 * ( n + ( j * ldz ) ) ] = 7.0;
		Zv[ ( 2 * ( n + ( j * ldz ) ) ) + 1 ] = -3.0;
	}
	const info = zlahqr( true, true, n, 0, n - 1, H, 1, n, 0, W, 1, 0, 0, n - 1, Z, 1, ldz, 0 );
	assert.equal( info, 0 );
	for ( j = 0; j < n; j++ ) {
		assert.equal( Zv[ 2 * ( n + ( j * ldz ) ) ], 7.0, 'padding row, column ' + j );
		assert.equal( Zv[ ( 2 * ( n + ( j * ldz ) ) ) + 1 ], -3.0, 'padding row, column ' + j );
	}
	// Z stays unitary: each column has unit norm.
	for ( j = 0; j < n; j++ ) {
		let s = 0.0;
		for ( i = 0; i < n; i++ ) {
			s += ( Zv[ 2 * ( i + ( j * ldz ) ) ] ** 2 ) + ( Zv[ ( 2 * ( i + ( j * ldz ) ) ) + 1 ] ** 2 );
		}
		assert.ok( Math.abs( s - 1.0 ) < 1e-12, 'column ' + j + ' norm ' + s );
	}
});
