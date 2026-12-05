// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgbtrf from './../lib/strided.js';

// FIXTURES //

import tridiag_4x4 from './fixtures/tridiag_4x4.json' with { type: 'json' };
import kl1_ku2_3x3 from './fixtures/kl1_ku2_3x3.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import m_zero from './fixtures/m_zero.json' with { type: 'json' };
import one_by_one from './fixtures/one_by_one.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import pivot_2x2 from './fixtures/pivot_2x2.json' with { type: 'json' };
import pentadiag_5x5 from './fixtures/pentadiag_5x5.json' with { type: 'json' };
import blocked_100x100_kl33 from './fixtures/blocked_100x100_kl33.json' with { type: 'json' };
import blocked_100x100_kl33_ku65 from './fixtures/blocked_100x100_kl33_ku65.json' with { type: 'json' };
import zgbtf2 from '../../zgbtf2/lib/base.js';
import zgbtrs from '../../zgbtrs/lib/base.js';

// FUNCTIONS //

function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch: actual ' + actual.length + ' vs expected ' + expected.length );
	// Normwise: entries at rounding level (mathematically zero) differ from
	// the reference by rounding, which only the array's scale can judge
	// (tickets 0133, 0145).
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
* Fills a complex band matrix (column-major, `LDAB = 2*KL+KU+1`) with the entries of the Fortran test's blocked case, `A(i,j) = ( MOD( 7*i*i + 13*j + 3*i*j, 23 ) - 11 )/4 + i*( MOD( 5*i + 3*j*j, 19 ) - 9 )/4` (1-based), which force row interchanges within the band.
*
* @private
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} kl - number of subdiagonals
* @param {NonNegativeInteger} ku - number of superdiagonals
* @returns {Complex128Array} band matrix
*/
function pivotingBand( N, kl, ku ) {
	const LDAB = ( 2 * kl ) + ku + 1;
	const AB = new Complex128Array( LDAB * N );
	const ABv = reinterpret( AB, 0 );
	let k;
	let i;
	let j;
	for ( j = 1; j <= N; j++ ) {
		for ( i = Math.max( 1, j - ku ); i <= Math.min( N, j + kl ); i++ ) {
			k = 2 * ( ( kl + ku + i - j ) + ( ( j - 1 ) * LDAB ) );
			ABv[ k ] = ( ( ( ( 7 * i * i ) + ( 13 * j ) + ( 3 * i * j ) ) % 23 ) - 11 ) / 4.0;
			ABv[ k + 1 ] = ( ( ( ( 5 * i ) + ( 3 * j * j ) ) % 19 ) - 9 ) / 4.0;
		}
	}
	return AB;
}


// TESTS //

test( 'zgbtrf: main export is a function', function t() {
	assert.strictEqual( typeof zgbtrf, 'function' );
});

test( 'zgbtrf: 4x4 tridiagonal (KL=1, KU=1)', function t() {
	const tc = tridiag_4x4;
	const AB = new Complex128Array( 4 * 4 );
	const ABv = reinterpret( AB, 0 );
	// Same setup as zgbtf2 test
	ABv[ (2 + 0 * 4) * 2 ] = 4; ABv[ (2 + 0 * 4) * 2 + 1 ] = 1;
	ABv[ (3 + 0 * 4) * 2 ] = -1; ABv[ (3 + 0 * 4) * 2 + 1 ] = 0;
	ABv[ (1 + 1 * 4) * 2 ] = -1; ABv[ (1 + 1 * 4) * 2 + 1 ] = 0;
	ABv[ (2 + 1 * 4) * 2 ] = 4; ABv[ (2 + 1 * 4) * 2 + 1 ] = 1;
	ABv[ (3 + 1 * 4) * 2 ] = -1; ABv[ (3 + 1 * 4) * 2 + 1 ] = 0;
	ABv[ (1 + 2 * 4) * 2 ] = -1; ABv[ (1 + 2 * 4) * 2 + 1 ] = 0;
	ABv[ (2 + 2 * 4) * 2 ] = 4; ABv[ (2 + 2 * 4) * 2 + 1 ] = 1;
	ABv[ (3 + 2 * 4) * 2 ] = -1; ABv[ (3 + 2 * 4) * 2 + 1 ] = 0;
	ABv[ (1 + 3 * 4) * 2 ] = -1; ABv[ (1 + 3 * 4) * 2 + 1 ] = 0;
	ABv[ (2 + 3 * 4) * 2 ] = 4; ABv[ (2 + 3 * 4) * 2 + 1 ] = 1;

	const IPIV = new Int32Array( 4 );
	const info = zgbtrf( 4, 4, 1, 1, AB, 1, 4, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( Array.from( ABv ), tc.AB, 1e-10, 'AB' );
	let i;
	for ( i = 0; i < tc.ipiv.length; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgbtrf: 3x3 with KL=1, KU=2', function t() {
	const tc = kl1_ku2_3x3;
	const AB = new Complex128Array( 5 * 3 );
	const ABv = reinterpret( AB, 0 );
	ABv[ (3 + 0 * 5) * 2 ] = 5; ABv[ (3 + 0 * 5) * 2 + 1 ] = 1;
	ABv[ (4 + 0 * 5) * 2 ] = 2; ABv[ (4 + 0 * 5) * 2 + 1 ] = 0;
	ABv[ (2 + 1 * 5) * 2 ] = 3; ABv[ (2 + 1 * 5) * 2 + 1 ] = 0;
	ABv[ (3 + 1 * 5) * 2 ] = 6; ABv[ (3 + 1 * 5) * 2 + 1 ] = 1;
	ABv[ (4 + 1 * 5) * 2 ] = 1; ABv[ (4 + 1 * 5) * 2 + 1 ] = 0;
	ABv[ (1 + 2 * 5) * 2 ] = 1; ABv[ (1 + 2 * 5) * 2 + 1 ] = 1;
	ABv[ (2 + 2 * 5) * 2 ] = 4; ABv[ (2 + 2 * 5) * 2 + 1 ] = 0;
	ABv[ (3 + 2 * 5) * 2 ] = 7; ABv[ (3 + 2 * 5) * 2 + 1 ] = 1;

	const IPIV = new Int32Array( 3 );
	const info = zgbtrf( 3, 3, 1, 2, AB, 1, 5, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( Array.from( ABv ), tc.AB, 1e-10, 'AB' );
	let i;
	for ( i = 0; i < tc.ipiv.length; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgbtrf: N=0 quick return', function t() {
	const tc = n_zero;
	const AB = new Complex128Array( 4 );
	const IPIV = new Int32Array( 1 );
	const info = zgbtrf( 3, 0, 1, 1, AB, 1, 4, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info );
});

test( 'zgbtrf: M=0 quick return', function t() {
	const tc = m_zero;
	const AB = new Complex128Array( 4 );
	const IPIV = new Int32Array( 1 );
	const info = zgbtrf( 0, 3, 1, 1, AB, 1, 4, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info );
});

test( 'zgbtrf: 1x1 matrix', function t() {
	const tc = one_by_one;
	const AB = new Complex128Array( [ 7, 2 ] );
	const IPIV = new Int32Array( 1 );
	const info = zgbtrf( 1, 1, 0, 0, AB, 1, 1, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( Array.from( reinterpret( AB, 0 ) ), tc.AB, 1e-10, 'AB' );
	assert.strictEqual( IPIV[ 0 ], tc.ipiv[ 0 ] - 1, 'ipiv[0]' );
});

test( 'zgbtrf: singular matrix', function t() {
	const tc = singular;
	const AB = new Complex128Array( 2 * 2 );
	const ABv = reinterpret( AB, 0 );
	ABv[ (0 + 1 * 2) * 2 ] = 1; ABv[ (0 + 1 * 2) * 2 + 1 ] = 1;
	const IPIV = new Int32Array( 2 );
	const info = zgbtrf( 2, 2, 0, 1, AB, 1, 2, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info );
});

test( 'zgbtrf: pivoting 2x2', function t() {
	const tc = pivot_2x2;
	const AB = new Complex128Array( 4 * 2 );
	const ABv = reinterpret( AB, 0 );
	ABv[ (2 + 0 * 4) * 2 ] = 1; ABv[ (2 + 0 * 4) * 2 + 1 ] = 0;
	ABv[ (3 + 0 * 4) * 2 ] = 3; ABv[ (3 + 0 * 4) * 2 + 1 ] = 0;
	ABv[ (1 + 1 * 4) * 2 ] = 2; ABv[ (1 + 1 * 4) * 2 + 1 ] = 0;
	ABv[ (2 + 1 * 4) * 2 ] = 4; ABv[ (2 + 1 * 4) * 2 + 1 ] = 0;

	const IPIV = new Int32Array( 2 );
	const info = zgbtrf( 2, 2, 1, 1, AB, 1, 4, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( Array.from( ABv ), tc.AB, 1e-10, 'AB' );
	let i;
	for ( i = 0; i < tc.ipiv.length; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgbtrf: 5x5 pentadiagonal (KL=2, KU=2)', function t() {
	const tc = pentadiag_5x5;
	// LDAB = 2*KL+KU+1 = 7, 5 columns
	const LDAB = 7;
	const kl = 2;
	const ku = 2;
	const kv = ku + kl; // = 4
	const AB = new Complex128Array( LDAB * 5 );
	const ABv = reinterpret( AB, 0 );

	// Build a complex pentadiagonal: diag=(6,1), super1=(-2,0), super2=(1,0),
	// sub1=(-2,0), sub2=(1,0)
	let j;
	for ( j = 0; j < 5; j++ ) {
		// Diagonal: row kv
		ABv[ (kv + j * LDAB) * 2 ] = 6; ABv[ (kv + j * LDAB) * 2 + 1 ] = 1;
		// super-diagonal 1: row kv-1
		if ( j > 0 ) {
			ABv[ ((kv - 1) + j * LDAB) * 2 ] = -2; ABv[ ((kv - 1) + j * LDAB) * 2 + 1 ] = 0;
		}
		// super-diagonal 2: row kv-2
		if ( j > 1 ) {
			ABv[ ((kv - 2) + j * LDAB) * 2 ] = 1; ABv[ ((kv - 2) + j * LDAB) * 2 + 1 ] = 0;
		}
		// sub-diagonal 1: row kv+1
		if ( j < 4 ) {
			ABv[ ((kv + 1) + j * LDAB) * 2 ] = -2; ABv[ ((kv + 1) + j * LDAB) * 2 + 1 ] = 0;
		}
		// sub-diagonal 2: row kv+2
		if ( j < 3 ) {
			ABv[ ((kv + 2) + j * LDAB) * 2 ] = 1; ABv[ ((kv + 2) + j * LDAB) * 2 + 1 ] = 0;
		}
	}

	const IPIV = new Int32Array( 5 );
	const info = zgbtrf( 5, 5, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info );
	assertArrayClose( Array.from( ABv ), tc.AB, 1e-10, 'AB' );
	let i;
	for ( i = 0; i < tc.ipiv.length; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgbtrf: 100x100 with KL=33 KU=33 (the reference runs unblocked: ILAENV gives NB = 1 for KU <= 64)', function t() {
	const N = 100;
	const kl = 33;
	const ku = 33;
	const kv = ku + kl;
	const LDAB = 2 * kl + ku + 1;
	const AB_orig = new Complex128Array( LDAB * N );
	const AB_origv = reinterpret( AB_orig, 0 );
	const AB = new Complex128Array( LDAB * N );
	const ABv = reinterpret( AB, 0 );
	const IPIV = new Int32Array( N );
	const b = new Complex128Array( N );
	const bv = reinterpret( b, 0 );
	let i, j, re, im, resid, bnorm, Are, Aim;

	// Build a diagonally dominant complex banded matrix
	for ( j = 0; j < N; j++ ) {
		AB_origv[ (kv + j * LDAB) * 2 ] = 10.0 * N + ( j + 1 );
		AB_origv[ (kv + j * LDAB) * 2 + 1 ] = 0.5 * ( j + 1 );
		for ( i = 1; i <= Math.min( kl, N - j - 1 ); i++ ) {
			AB_origv[ (kv + i + j * LDAB) * 2 ] = -1.0 + 0.01 * i;
			AB_origv[ (kv + i + j * LDAB) * 2 + 1 ] = 0.1;
		}
		for ( i = 1; i <= Math.min( ku, j ); i++ ) {
			AB_origv[ (kv - i + j * LDAB) * 2 ] = -1.0 + 0.02 * i;
			AB_origv[ (kv - i + j * LDAB) * 2 + 1 ] = -0.1;
		}
	}

	// Copy for factorization
	for ( i = 0; i < AB_origv.length; i++ ) {
		ABv[ i ] = AB_origv[ i ];
	}

	// Known solution: x_true[k] = (k+1, 0.5*(k+1))
	// Compute b = A * x_true using banded structure
	for ( i = 0; i < N; i++ ) {
		re = 0.0;
		im = 0.0;
		for ( j = Math.max( 0, i - kl ); j <= Math.min( N - 1, i + ku ); j++ ) {
			Are = AB_origv[ (kv + i - j + j * LDAB) * 2 ];
			Aim = AB_origv[ (kv + i - j + j * LDAB) * 2 + 1 ];
			// x_true[j] = (j+1) + 0.5*(j+1)*i
			re += Are * ( j + 1 ) - Aim * 0.5 * ( j + 1 );
			im += Aim * ( j + 1 ) + Are * 0.5 * ( j + 1 );
		}
		bv[ i * 2 ] = re;
		bv[ i * 2 + 1 ] = im;
	}

	// Factorize
	const tc = blocked_100x100_kl33;
	const info = zgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info should match reference' );

	// Compare the factorization itself against the Fortran reference output.
	// The solve residual below is too forgiving on its own: this matrix is
	// strongly diagonally dominant and the residual is normalized by
	// ||b|| ~ 1000*||x||, which let a blocked-path off-by-one (trailing update
	// one column short) pass undetected.
	assertArrayClose( Array.from( ABv ), tc.AB, 1e-10, 'AB' );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}

	// Solve using zgbtrs
	zgbtrs( 'no-transpose', N, kl, ku, 1, AB, 1, LDAB, 0, IPIV, 1, 0, b, 1, N, 0 );

	// Verify solution: b should now contain x_true
	bnorm = 0.0;
	resid = 0.0;
	for ( i = 0; i < N; i++ ) {
		re = bv[ i * 2 ] - ( i + 1 );
		im = bv[ i * 2 + 1 ] - 0.5 * ( i + 1 );
		resid += re * re + im * im;
		bnorm += ( i + 1 ) * ( i + 1 ) + 0.25 * ( i + 1 ) * ( i + 1 );
	}
	resid = Math.sqrt( resid ) / Math.sqrt( bnorm );
	assert.ok( resid < 1e-4, 'relative residual should be small: ' + resid );
});

test( 'zgbtrf: blocked path 100x100 with KL=33 KU=65 (ILAENV gives NB = 32 <= KL), with pivoting, matches the reference', function t() {
	const tc = blocked_100x100_kl33_ku65;
	const N = 100;
	const kl = 33;
	const ku = 65;
	const LDAB = ( 2 * kl ) + ku + 1;
	const AB = pivotingBand( N, kl, ku );
	const IPIV = new Int32Array( N );
	let i;

	const info = zgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assertArrayClose( Array.from( reinterpret( AB, 0 ) ), tc.AB, 1e-12, 'AB' );
	for ( i = 0; i < N; i++ ) {
		assert.strictEqual( IPIV[ i ], tc.ipiv[ i ] - 1, 'ipiv[' + i + ']' );
	}
});

test( 'zgbtrf: KL >= 32 but KU <= 64 takes the unblocked path, as the reference does (ticket 0049)', function t() {
	// The JS used NB = 32 for every band, so it blocked whenever KL >= 32; the reference's ILAENV( 1, 'ZGBTRF' ) is 1 for KU <= 64, so ZGBTRF calls ZGBTF2. The blocked path differs from ZGBTF2 by rounding, so the factors must equal ZGBTF2's bit for bit:
	const N = 100;
	const kl = 33;
	const ku = 64;
	const LDAB = ( 2 * kl ) + ku + 1;
	const AB = pivotingBand( N, kl, ku );
	const expected = new Complex128Array( reinterpret( AB, 0 ) );
	const IPIV = new Int32Array( N );
	const IPIV2 = new Int32Array( N );

	const info = zgbtrf( N, N, kl, ku, AB, 1, LDAB, 0, IPIV, 1, 0 );
	const info2 = zgbtf2( N, N, kl, ku, expected, 1, LDAB, 0, IPIV2, 1, 0 );
	assert.strictEqual( info, info2, 'info' );
	assert.deepStrictEqual( Array.from( reinterpret( AB, 0 ) ), Array.from( reinterpret( expected, 0 ) ), 'AB' );
	assert.deepStrictEqual( Array.from( IPIV ), Array.from( IPIV2 ), 'IPIV' );
});
