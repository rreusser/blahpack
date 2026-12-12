// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { importWithConstants } from '../../../../test/harness/constants.js';
import zhgeqz from './../lib/strided.js';
import base from './../lib/base.js';

// FIXTURES //

import n_eq_0 from './fixtures/n_eq_0.json' with { type: 'json' };
import n_eq_1 from './fixtures/n_eq_1.json' with { type: 'json' };
import eig_only_3x3 from './fixtures/eig_only_3x3.json' with { type: 'json' };
import schur_3x3 from './fixtures/schur_3x3.json' with { type: 'json' };
import schur_4x4 from './fixtures/schur_4x4.json' with { type: 'json' };
import ihi_lt_ilo from './fixtures/ihi_lt_ilo.json' with { type: 'json' };
import partial_4x4 from './fixtures/partial_4x4.json' with { type: 'json' };
import partial_4x4_accumulate from './fixtures/partial_4x4_accumulate.json' with { type: 'json' };
import eig_only_4x4 from './fixtures/eig_only_4x4.json' with { type: 'json' };
import schur_2x2 from './fixtures/schur_2x2.json' with { type: 'json' };
import zero_t_diag_3x3 from './fixtures/zero_t_diag_3x3.json' with { type: 'json' };
import zero_t_last_3x3 from './fixtures/zero_t_last_3x3.json' with { type: 'json' };
import diagonal_3x3 from './fixtures/diagonal_3x3.json' with { type: 'json' };
import accumulate_qz from './fixtures/accumulate_qz.json' with { type: 'json' };
import exceptional_shift_5x5 from './fixtures/exceptional_shift_5x5.json' with { type: 'json' };
import shift_sign_3x3 from './fixtures/shift_sign_3x3.json' with { type: 'json' };
import shift_sign_2x2 from './fixtures/shift_sign_2x2.json' with { type: 'json' };
import sqrt_signed_zero_2x2 from './fixtures/sqrt_signed_zero_2x2.json' with { type: 'json' };
import mixed_arith_complex_2x2 from './fixtures/mixed_arith_complex_2x2.json' with { type: 'json' };
import mixed_arith_signed_zero_2x2 from './fixtures/mixed_arith_signed_zero_2x2.json' with { type: 'json' };
import ilazr2_scale_3x3 from './fixtures/ilazr2_scale_3x3.json' with { type: 'json' };
import exceptional_shift_5x5_bits from './fixtures/exceptional_shift_5x5_bits.json' with { type: 'json' };
import deflate_ilast_tie from './fixtures/deflate_ilast_tie.json' with { type: 'json' };
import deflate_interior_tie from './fixtures/deflate_interior_tie.json' with { type: 'json' };
import { EXACT_ONLY } from '../../../../test/harness/exact.js';

const FLOAT64_SMALLEST_NORMAL = 2.2250738585072014e-308;

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch (' + actual.length + ' vs ' + expected.length + ')' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Build an NxN complex column-major matrix from flat interleaved doubles.
* Returns { data: Float64Array, s1: 2, s2: 2*N, offset: 0 }
*/
function makeMatrix( N ) {
	return {
		data: new Complex128Array( N * N ),
		s1: 1,
		s2: N,
		offset: 0
	};
}

/**
* Set complex element (i, j) in a matrix (0-based).
*/
function mset( m, N, i, j, re, im ) {
	const mv = reinterpret( m.data, 0 );
	const idx = ( m.offset + i * m.s1 + j * m.s2 ) * 2;
	mv[ idx ] = re;
	mv[ idx + 1 ] = im;
}

/**
* Get column j of an NxN matrix as a flat array of 2*N doubles.
*/
function getCol( m, N, j ) {
	const mv = reinterpret( m.data, 0 );
	const col = [];
	let idx, i;
	for ( i = 0; i < N; i++ ) {
		idx = ( m.offset + i * m.s1 + j * m.s2 ) * 2;
		col.push( mv[ idx ], mv[ idx + 1 ] );
	}
	return col;
}

// TESTS //

test( 'zhgeqz: n_eq_0', function t() {
	const tc = n_eq_0;
	const H = new Complex128Array( 0 );
	const T = new Complex128Array( 0 );
	const Q = new Complex128Array( 0 );
	const Z = new Complex128Array( 0 );
	const ALPHA = new Complex128Array( 0 );
	const BETA = new Complex128Array( 0 );
	const WORK = new Complex128Array( 1 );
	const RWORK = new Float64Array( 1 );

	const info = zhgeqz( 'eigenvalues', 'none', 'none', 0, 0, -1,
		H, 1, 0, 0,
		T, 1, 0, 0,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Q, 1, 0, 0,
		Z, 1, 0, 0,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
});

test( 'zhgeqz: n_eq_1', function t() {
	const tc = n_eq_1;
	const n = 1;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( 1 );
	const BETA = new Complex128Array( 1 );
	const WORK = new Complex128Array( 1 );
	const RWORK = new Float64Array( 1 );

	mset( Hm, n, 0, 0, 3.0, 1.0 );
	mset( Tm, n, 0, 0, 2.0, 0.5 );

	const info = zhgeqz( 'schur', 'initialize', 'initialize', n, 0, 0,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-13, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-13, 'beta' );
	assertArrayClose( getCol( Hm, n, 0 ), tc.H, 1e-13, 'H' );
	assertArrayClose( getCol( Tm, n, 0 ), tc.T, 1e-13, 'T' );
	assertArrayClose( getCol( Qm, n, 0 ), tc.Q, 1e-13, 'Q' );
	assertArrayClose( getCol( Zm, n, 0 ), tc.Z, 1e-13, 'Z' );
});

test( 'zhgeqz: eig_only_3x3', function t() {
	const tc = eig_only_3x3;
	const n = 3;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 2.0, 1.0 );
	mset( Hm, n, 0, 1, 1.0, 0.5 );
	mset( Hm, n, 0, 2, 0.5, -0.5 );
	mset( Hm, n, 1, 0, 1.0, -1.0 );
	mset( Hm, n, 1, 1, 3.0, 0.0 );
	mset( Hm, n, 1, 2, 1.0, 1.0 );
	mset( Hm, n, 2, 1, 0.5, 0.5 );
	mset( Hm, n, 2, 2, 4.0, -1.0 );

	mset( Tm, n, 0, 0, 3.0, 0.0 );
	mset( Tm, n, 0, 1, 1.0, 0.5 );
	mset( Tm, n, 0, 2, 0.5, 0.5 );
	mset( Tm, n, 1, 1, 2.0, 1.0 );
	mset( Tm, n, 1, 2, 1.0, 0.0 );
	mset( Tm, n, 2, 2, 1.0, 0.5 );

	const info = zhgeqz( 'eigenvalues', 'none', 'none', n, 0, 2,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-12, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-12, 'beta' );
});

test( 'zhgeqz: schur_3x3', function t() {
	const tc = schur_3x3;
	const n = 3;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 2.0, 1.0 );
	mset( Hm, n, 0, 1, 1.0, 0.5 );
	mset( Hm, n, 0, 2, 0.5, -0.5 );
	mset( Hm, n, 1, 0, 1.0, -1.0 );
	mset( Hm, n, 1, 1, 3.0, 0.0 );
	mset( Hm, n, 1, 2, 1.0, 1.0 );
	mset( Hm, n, 2, 1, 0.5, 0.5 );
	mset( Hm, n, 2, 2, 4.0, -1.0 );

	mset( Tm, n, 0, 0, 3.0, 0.0 );
	mset( Tm, n, 0, 1, 1.0, 0.5 );
	mset( Tm, n, 0, 2, 0.5, 0.5 );
	mset( Tm, n, 1, 1, 2.0, 1.0 );
	mset( Tm, n, 1, 2, 1.0, 0.0 );
	mset( Tm, n, 2, 2, 1.0, 0.5 );

	const info = zhgeqz( 'schur', 'initialize', 'initialize', n, 0, 2,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-12, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-12, 'beta' );
	assertArrayClose( getCol( Hm, n, 0 ), tc.H_col1, 1e-12, 'H_col1' );
	assertArrayClose( getCol( Hm, n, 1 ), tc.H_col2, 1e-12, 'H_col2' );
	assertArrayClose( getCol( Hm, n, 2 ), tc.H_col3, 1e-12, 'H_col3' );
	assertArrayClose( getCol( Tm, n, 0 ), tc.T_col1, 1e-12, 'T_col1' );
	assertArrayClose( getCol( Tm, n, 1 ), tc.T_col2, 1e-12, 'T_col2' );
	assertArrayClose( getCol( Tm, n, 2 ), tc.T_col3, 1e-12, 'T_col3' );
	assertArrayClose( getCol( Qm, n, 0 ), tc.Q_col1, 1e-12, 'Q_col1' );
	assertArrayClose( getCol( Qm, n, 1 ), tc.Q_col2, 1e-12, 'Q_col2' );
	assertArrayClose( getCol( Qm, n, 2 ), tc.Q_col3, 1e-12, 'Q_col3' );
	assertArrayClose( getCol( Zm, n, 0 ), tc.Z_col1, 1e-12, 'Z_col1' );
	assertArrayClose( getCol( Zm, n, 1 ), tc.Z_col2, 1e-12, 'Z_col2' );
	assertArrayClose( getCol( Zm, n, 2 ), tc.Z_col3, 1e-12, 'Z_col3' );
});

test( 'zhgeqz: schur_4x4', function t() {
	const tc = schur_4x4;
	const n = 4;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 1.0, 0.5 );
	mset( Hm, n, 0, 1, 2.0, -1.0 );
	mset( Hm, n, 0, 2, 0.5, 0.5 );
	mset( Hm, n, 0, 3, 1.0, 0.0 );
	mset( Hm, n, 1, 0, 0.5, 0.3 );
	mset( Hm, n, 1, 1, 3.0, 1.0 );
	mset( Hm, n, 1, 2, 1.0, -0.5 );
	mset( Hm, n, 1, 3, 0.5, 1.0 );
	mset( Hm, n, 2, 1, 0.8, -0.2 );
	mset( Hm, n, 2, 2, 2.0, 0.0 );
	mset( Hm, n, 2, 3, 1.5, 0.5 );
	mset( Hm, n, 3, 2, 0.3, 0.1 );
	mset( Hm, n, 3, 3, 4.0, -0.5 );

	mset( Tm, n, 0, 0, 2.0, 0.0 );
	mset( Tm, n, 0, 1, 0.5, 0.5 );
	mset( Tm, n, 0, 2, 0.0, 1.0 );
	mset( Tm, n, 0, 3, 0.5, 0.0 );
	mset( Tm, n, 1, 1, 3.0, 1.0 );
	mset( Tm, n, 1, 2, 1.0, 0.0 );
	mset( Tm, n, 1, 3, 0.5, -0.5 );
	mset( Tm, n, 2, 2, 1.0, 0.5 );
	mset( Tm, n, 2, 3, 0.5, 0.5 );
	mset( Tm, n, 3, 3, 2.0, -1.0 );

	const info = zhgeqz( 'schur', 'initialize', 'initialize', n, 0, 3,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-11, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-11, 'beta' );
	assertArrayClose( getCol( Hm, n, 0 ), tc.H_col1, 1e-11, 'H_col1' );
	assertArrayClose( getCol( Hm, n, 1 ), tc.H_col2, 1e-11, 'H_col2' );
	assertArrayClose( getCol( Hm, n, 2 ), tc.H_col3, 1e-11, 'H_col3' );
	assertArrayClose( getCol( Hm, n, 3 ), tc.H_col4, 1e-11, 'H_col4' );
	assertArrayClose( getCol( Tm, n, 0 ), tc.T_col1, 1e-11, 'T_col1' );
	assertArrayClose( getCol( Tm, n, 1 ), tc.T_col2, 1e-11, 'T_col2' );
	assertArrayClose( getCol( Tm, n, 2 ), tc.T_col3, 1e-11, 'T_col3' );
	assertArrayClose( getCol( Tm, n, 3 ), tc.T_col4, 1e-11, 'T_col4' );
	assertArrayClose( getCol( Qm, n, 0 ), tc.Q_col1, 1e-11, 'Q_col1' );
	assertArrayClose( getCol( Qm, n, 1 ), tc.Q_col2, 1e-11, 'Q_col2' );
	assertArrayClose( getCol( Qm, n, 2 ), tc.Q_col3, 1e-11, 'Q_col3' );
	assertArrayClose( getCol( Qm, n, 3 ), tc.Q_col4, 1e-11, 'Q_col4' );
	assertArrayClose( getCol( Zm, n, 0 ), tc.Z_col1, 1e-11, 'Z_col1' );
	assertArrayClose( getCol( Zm, n, 1 ), tc.Z_col2, 1e-11, 'Z_col2' );
	assertArrayClose( getCol( Zm, n, 2 ), tc.Z_col3, 1e-11, 'Z_col3' );
	assertArrayClose( getCol( Zm, n, 3 ), tc.Z_col4, 1e-11, 'Z_col4' );
});

test( 'zhgeqz: ihi_lt_ilo', function t() {
	const tc = ihi_lt_ilo;
	const n = 3;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 5.0, 1.0 );
	mset( Hm, n, 1, 1, 3.0, -1.0 );
	mset( Hm, n, 2, 2, 1.0, 2.0 );
	mset( Tm, n, 0, 0, 2.0, 0.0 );
	mset( Tm, n, 1, 1, 1.0, 0.5 );
	mset( Tm, n, 2, 2, 3.0, -0.5 );

	const info = zhgeqz( 'schur', 'initialize', 'initialize', n, 1, 0,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-13, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-13, 'beta' );
});

test( 'zhgeqz: partial_4x4', function t() {
	const tc = partial_4x4;
	const n = 4;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 1.0, 0.0 );
	mset( Hm, n, 0, 1, 0.5, 0.5 );
	mset( Hm, n, 0, 2, 0.0, 1.0 );
	mset( Hm, n, 0, 3, 0.5, 0.0 );
	mset( Hm, n, 1, 1, 2.0, 1.0 );
	mset( Hm, n, 1, 2, 1.0, -0.5 );
	mset( Hm, n, 1, 3, 0.5, 0.5 );
	mset( Hm, n, 2, 1, 0.8, 0.3 );
	mset( Hm, n, 2, 2, 3.0, 0.0 );
	mset( Hm, n, 2, 3, 1.0, 1.0 );
	mset( Hm, n, 3, 3, 4.0, -1.0 );

	mset( Tm, n, 0, 0, 2.0, 0.0 );
	mset( Tm, n, 0, 1, 0.5, 0.0 );
	mset( Tm, n, 0, 2, 0.0, 0.5 );
	mset( Tm, n, 0, 3, 1.0, 0.0 );
	mset( Tm, n, 1, 1, 1.0, 0.5 );
	mset( Tm, n, 1, 2, 0.5, 0.0 );
	mset( Tm, n, 1, 3, 0.0, 0.5 );
	mset( Tm, n, 2, 2, 3.0, 0.0 );
	mset( Tm, n, 2, 3, 1.0, -0.5 );
	mset( Tm, n, 3, 3, 1.0, 0.0 );

	const info = zhgeqz( 'schur', 'initialize', 'initialize', n, 1, 2,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-12, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-12, 'beta' );
	assertArrayClose( getCol( Hm, n, 0 ), tc.H_col1, 1e-12, 'H_col1' );
	assertArrayClose( getCol( Hm, n, 1 ), tc.H_col2, 1e-12, 'H_col2' );
	assertArrayClose( getCol( Hm, n, 2 ), tc.H_col3, 1e-12, 'H_col3' );
	assertArrayClose( getCol( Hm, n, 3 ), tc.H_col4, 1e-12, 'H_col4' );
	assertArrayClose( getCol( Tm, n, 0 ), tc.T_col1, 1e-12, 'T_col1' );
	assertArrayClose( getCol( Tm, n, 1 ), tc.T_col2, 1e-12, 'T_col2' );
	assertArrayClose( getCol( Tm, n, 2 ), tc.T_col3, 1e-12, 'T_col3' );
	assertArrayClose( getCol( Tm, n, 3 ), tc.T_col4, 1e-12, 'T_col4' );
	assertArrayClose( getCol( Qm, n, 0 ), tc.Q_col1, 1e-12, 'Q_col1' );
	assertArrayClose( getCol( Qm, n, 1 ), tc.Q_col2, 1e-12, 'Q_col2' );
	assertArrayClose( getCol( Qm, n, 2 ), tc.Q_col3, 1e-12, 'Q_col3' );
	assertArrayClose( getCol( Qm, n, 3 ), tc.Q_col4, 1e-12, 'Q_col4' );
	assertArrayClose( getCol( Zm, n, 0 ), tc.Z_col1, 1e-12, 'Z_col1' );
	assertArrayClose( getCol( Zm, n, 1 ), tc.Z_col2, 1e-12, 'Z_col2' );
	assertArrayClose( getCol( Zm, n, 2 ), tc.Z_col3, 1e-12, 'Z_col3' );
	assertArrayClose( getCol( Zm, n, 3 ), tc.Z_col4, 1e-12, 'Z_col4' );
});

test( 'zhgeqz: partial_4x4_accumulate (ILO=2, complex T(1,1), COMPQ=COMPZ=update on dense Q, Z)', function t() {
	const tc = partial_4x4_accumulate;
	const n = 4;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );
	let i;
	let j;

	mset( Hm, n, 0, 0, 1.0, 0.0 );
	mset( Hm, n, 0, 1, 0.5, 0.5 );
	mset( Hm, n, 0, 2, 0.0, 1.0 );
	mset( Hm, n, 0, 3, 0.5, 0.0 );
	mset( Hm, n, 1, 1, 2.0, 1.0 );
	mset( Hm, n, 1, 2, 1.0, -0.5 );
	mset( Hm, n, 1, 3, 0.5, 0.5 );
	mset( Hm, n, 2, 1, 0.8, 0.3 );
	mset( Hm, n, 2, 2, 3.0, 0.0 );
	mset( Hm, n, 2, 3, 1.0, 1.0 );
	mset( Hm, n, 3, 3, 4.0, -1.0 );

	mset( Tm, n, 0, 0, 2.0, 1.0 );
	mset( Tm, n, 0, 1, 0.5, 0.0 );
	mset( Tm, n, 0, 2, 0.0, 0.5 );
	mset( Tm, n, 0, 3, 1.0, 0.0 );
	mset( Tm, n, 1, 1, 1.0, 0.5 );
	mset( Tm, n, 1, 2, 0.5, 0.0 );
	mset( Tm, n, 1, 3, 0.0, 0.5 );
	mset( Tm, n, 2, 2, 3.0, 0.0 );
	mset( Tm, n, 2, 3, 1.0, -0.5 );
	mset( Tm, n, 3, 3, 1.0, 0.0 );

	for ( j = 1; j <= n; j++ ) {
		for ( i = 1; i <= n; i++ ) {
			mset( Qm, n, i - 1, j - 1, ( 0.1 * i ) + ( 0.3 * j ), ( 0.2 * i ) - ( 0.1 * j ) );
			mset( Zm, n, i - 1, j - 1, ( 0.2 * i ) - ( 0.1 * j ), ( 0.1 * i ) + ( 0.4 * j ) );
		}
	}

	const info = zhgeqz( 'schur', 'update', 'update', n, 1, 2,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-12, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-12, 'beta' );
	assertArrayClose( getCol( Hm, n, 0 ), tc.H_col1, 1e-12, 'H_col1' );
	assertArrayClose( getCol( Hm, n, 1 ), tc.H_col2, 1e-12, 'H_col2' );
	assertArrayClose( getCol( Hm, n, 2 ), tc.H_col3, 1e-12, 'H_col3' );
	assertArrayClose( getCol( Hm, n, 3 ), tc.H_col4, 1e-12, 'H_col4' );
	assertArrayClose( getCol( Tm, n, 0 ), tc.T_col1, 1e-12, 'T_col1' );
	assertArrayClose( getCol( Tm, n, 1 ), tc.T_col2, 1e-12, 'T_col2' );
	assertArrayClose( getCol( Tm, n, 2 ), tc.T_col3, 1e-12, 'T_col3' );
	assertArrayClose( getCol( Tm, n, 3 ), tc.T_col4, 1e-12, 'T_col4' );
	assertArrayClose( getCol( Qm, n, 0 ), tc.Q_col1, 1e-12, 'Q_col1' );
	assertArrayClose( getCol( Qm, n, 1 ), tc.Q_col2, 1e-12, 'Q_col2' );
	assertArrayClose( getCol( Qm, n, 2 ), tc.Q_col3, 1e-12, 'Q_col3' );
	assertArrayClose( getCol( Qm, n, 3 ), tc.Q_col4, 1e-12, 'Q_col4' );
	assertArrayClose( getCol( Zm, n, 0 ), tc.Z_col1, 1e-12, 'Z_col1' );
	assertArrayClose( getCol( Zm, n, 1 ), tc.Z_col2, 1e-12, 'Z_col2' );
	assertArrayClose( getCol( Zm, n, 2 ), tc.Z_col3, 1e-12, 'Z_col3' );
	assertArrayClose( getCol( Zm, n, 3 ), tc.Z_col4, 1e-12, 'Z_col4' );
});

test( 'zhgeqz: eig_only_4x4', function t() {
	const tc = eig_only_4x4;
	const n = 4;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 1.0, 0.5 );
	mset( Hm, n, 0, 1, 2.0, -1.0 );
	mset( Hm, n, 0, 2, 0.5, 0.5 );
	mset( Hm, n, 0, 3, 1.0, 0.0 );
	mset( Hm, n, 1, 0, 0.5, 0.3 );
	mset( Hm, n, 1, 1, 3.0, 1.0 );
	mset( Hm, n, 1, 2, 1.0, -0.5 );
	mset( Hm, n, 1, 3, 0.5, 1.0 );
	mset( Hm, n, 2, 1, 0.8, -0.2 );
	mset( Hm, n, 2, 2, 2.0, 0.0 );
	mset( Hm, n, 2, 3, 1.5, 0.5 );
	mset( Hm, n, 3, 2, 0.3, 0.1 );
	mset( Hm, n, 3, 3, 4.0, -0.5 );

	mset( Tm, n, 0, 0, 2.0, 0.0 );
	mset( Tm, n, 0, 1, 0.5, 0.5 );
	mset( Tm, n, 0, 2, 0.0, 1.0 );
	mset( Tm, n, 0, 3, 0.5, 0.0 );
	mset( Tm, n, 1, 1, 3.0, 1.0 );
	mset( Tm, n, 1, 2, 1.0, 0.0 );
	mset( Tm, n, 1, 3, 0.5, -0.5 );
	mset( Tm, n, 2, 2, 1.0, 0.5 );
	mset( Tm, n, 2, 3, 0.5, 0.5 );
	mset( Tm, n, 3, 3, 2.0, -1.0 );

	const info = zhgeqz( 'eigenvalues', 'none', 'none', n, 0, 3,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-11, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-11, 'beta' );
});

test( 'zhgeqz: schur_2x2', function t() {
	const tc = schur_2x2;
	const n = 2;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 1.0, 2.0 );
	mset( Hm, n, 0, 1, 3.0, -1.0 );
	mset( Hm, n, 1, 0, 0.5, 0.5 );
	mset( Hm, n, 1, 1, 4.0, 1.0 );

	mset( Tm, n, 0, 0, 2.0, 0.0 );
	mset( Tm, n, 0, 1, 1.0, 1.0 );
	mset( Tm, n, 1, 1, 3.0, -0.5 );

	const info = zhgeqz( 'schur', 'initialize', 'initialize', n, 0, 1,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-12, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-12, 'beta' );
	assertArrayClose( getCol( Hm, n, 0 ), tc.H_col1, 1e-12, 'H_col1' );
	assertArrayClose( getCol( Hm, n, 1 ), tc.H_col2, 1e-12, 'H_col2' );
	assertArrayClose( getCol( Tm, n, 0 ), tc.T_col1, 1e-12, 'T_col1' );
	assertArrayClose( getCol( Tm, n, 1 ), tc.T_col2, 1e-12, 'T_col2' );
	assertArrayClose( getCol( Qm, n, 0 ), tc.Q_col1, 1e-12, 'Q_col1' );
	assertArrayClose( getCol( Qm, n, 1 ), tc.Q_col2, 1e-12, 'Q_col2' );
	assertArrayClose( getCol( Zm, n, 0 ), tc.Z_col1, 1e-12, 'Z_col1' );
	assertArrayClose( getCol( Zm, n, 1 ), tc.Z_col2, 1e-12, 'Z_col2' );
});

test( 'zhgeqz: zero_t_diag_3x3', function t() {
	const tc = zero_t_diag_3x3;
	const n = 3;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 2.0, 1.0 );
	mset( Hm, n, 0, 1, 1.0, 0.5 );
	mset( Hm, n, 0, 2, 0.5, -0.5 );
	mset( Hm, n, 1, 0, 1.0, -1.0 );
	mset( Hm, n, 1, 1, 3.0, 0.0 );
	mset( Hm, n, 1, 2, 1.0, 1.0 );
	mset( Hm, n, 2, 1, 0.5, 0.5 );
	mset( Hm, n, 2, 2, 4.0, -1.0 );

	mset( Tm, n, 0, 0, 3.0, 0.0 );
	mset( Tm, n, 0, 1, 1.0, 0.5 );
	mset( Tm, n, 0, 2, 0.5, 0.5 );
	mset( Tm, n, 1, 1, 0.0, 0.0 );
	mset( Tm, n, 1, 2, 1.0, 0.0 );
	mset( Tm, n, 2, 2, 1.0, 0.5 );

	const info = zhgeqz( 'schur', 'initialize', 'initialize', n, 0, 2,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-12, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-12, 'beta' );
});

test( 'zhgeqz: zero_t_last_3x3', function t() {
	const tc = zero_t_last_3x3;
	const n = 3;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 2.0, 1.0 );
	mset( Hm, n, 0, 1, 1.0, 0.5 );
	mset( Hm, n, 0, 2, 0.5, -0.5 );
	mset( Hm, n, 1, 0, 1.0, -1.0 );
	mset( Hm, n, 1, 1, 3.0, 0.0 );
	mset( Hm, n, 1, 2, 1.0, 1.0 );
	mset( Hm, n, 2, 1, 0.5, 0.5 );
	mset( Hm, n, 2, 2, 4.0, -1.0 );

	mset( Tm, n, 0, 0, 3.0, 0.0 );
	mset( Tm, n, 0, 1, 1.0, 0.5 );
	mset( Tm, n, 0, 2, 0.5, 0.5 );
	mset( Tm, n, 1, 1, 2.0, 1.0 );
	mset( Tm, n, 1, 2, 1.0, 0.0 );
	mset( Tm, n, 2, 2, 0.0, 0.0 );

	const info = zhgeqz( 'schur', 'initialize', 'initialize', n, 0, 2,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-12, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-12, 'beta' );
});

test( 'zhgeqz: diagonal_3x3', function t() {
	const tc = diagonal_3x3;
	const n = 3;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 1.0, 2.0 );
	mset( Hm, n, 0, 1, 0.5, 0.5 );
	mset( Hm, n, 0, 2, 0.0, 1.0 );
	mset( Hm, n, 1, 1, 3.0, -1.0 );
	mset( Hm, n, 1, 2, 1.0, 0.0 );
	mset( Hm, n, 2, 2, 2.0, 0.5 );

	mset( Tm, n, 0, 0, 1.0, 0.0 );
	mset( Tm, n, 0, 1, 0.5, 0.0 );
	mset( Tm, n, 0, 2, 0.0, 0.5 );
	mset( Tm, n, 1, 1, 2.0, 0.0 );
	mset( Tm, n, 1, 2, 1.0, 0.0 );
	mset( Tm, n, 2, 2, 3.0, 0.0 );

	const info = zhgeqz( 'eigenvalues', 'none', 'none', n, 0, 2,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-12, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-12, 'beta' );
});

test( 'zhgeqz: accumulate_qz (COMPQ=V, COMPZ=V)', function t() {
	const tc = accumulate_qz;
	const n = 3;
	const Hm = makeMatrix( n );
	const Tm = makeMatrix( n );
	const Qm = makeMatrix( n );
	const Zm = makeMatrix( n );
	const ALPHA = new Complex128Array( n );
	const BETA = new Complex128Array( n );
	const WORK = new Complex128Array( n );
	const RWORK = new Float64Array( n );

	mset( Hm, n, 0, 0, 2.0, 1.0 );
	mset( Hm, n, 0, 1, 1.0, 0.5 );
	mset( Hm, n, 0, 2, 0.5, -0.5 );
	mset( Hm, n, 1, 0, 1.0, -1.0 );
	mset( Hm, n, 1, 1, 3.0, 0.0 );
	mset( Hm, n, 1, 2, 1.0, 1.0 );
	mset( Hm, n, 2, 1, 0.5, 0.5 );
	mset( Hm, n, 2, 2, 4.0, -1.0 );

	mset( Tm, n, 0, 0, 3.0, 0.0 );
	mset( Tm, n, 0, 1, 1.0, 0.5 );
	mset( Tm, n, 0, 2, 0.5, 0.5 );
	mset( Tm, n, 1, 1, 2.0, 1.0 );
	mset( Tm, n, 1, 2, 1.0, 0.0 );
	mset( Tm, n, 2, 2, 1.0, 0.5 );

	// Initialize Q,Z to identity
	mset( Qm, n, 0, 0, 1.0, 0.0 );
	mset( Qm, n, 1, 1, 1.0, 0.0 );
	mset( Qm, n, 2, 2, 1.0, 0.0 );
	mset( Zm, n, 0, 0, 1.0, 0.0 );
	mset( Zm, n, 1, 1, 1.0, 0.0 );
	mset( Zm, n, 2, 2, 1.0, 0.0 );

	const info = zhgeqz( 'schur', 'update', 'update', n, 0, 2,
		Hm.data, Hm.s1, Hm.s2, Hm.offset,
		Tm.data, Tm.s1, Tm.s2, Tm.offset,
		ALPHA, 1, 0,
		BETA, 1, 0,
		Qm.data, Qm.s1, Qm.s2, Qm.offset,
		Zm.data, Zm.s1, Zm.s2, Zm.offset,
		WORK, 1, 0,
		RWORK, 1, 0
	);
	assert.equal( info, tc.info );
	assert.equal( reinterpret( WORK, 0 )[ 0 ], tc.work1, 'WORK[0] = N, the optimal workspace size' );
	assertArrayClose( Array.from( reinterpret( ALPHA, 0 ) ), tc.alpha, 1e-12, 'alpha' );
	assertArrayClose( Array.from( reinterpret( BETA, 0 ) ), tc.beta, 1e-12, 'beta' );
	assertArrayClose( getCol( Qm, n, 0 ), tc.Q_col1, 1e-12, 'Q_col1' );
	assertArrayClose( getCol( Qm, n, 1 ), tc.Q_col2, 1e-12, 'Q_col2' );
	assertArrayClose( getCol( Qm, n, 2 ), tc.Q_col3, 1e-12, 'Q_col3' );
	assertArrayClose( getCol( Zm, n, 0 ), tc.Z_col1, 1e-12, 'Z_col1' );
	assertArrayClose( getCol( Zm, n, 1 ), tc.Z_col2, 1e-12, 'Z_col2' );
	assertArrayClose( getCol( Zm, n, 2 ), tc.Z_col3, 1e-12, 'Z_col3' );
});


// PROPERTY HELPERS //

/**
* Builds an NxN column-major Complex128Array from `[ i, j, re, im ]` entries.
*/
function cmat( N, entries ) {
	const A = new Complex128Array( N * N );
	const v = reinterpret( A, 0 );
	let k;
	for ( k = 0; k < entries.length; k++ ) {
		v[ 2 * ( entries[ k ][ 0 ] + ( entries[ k ][ 1 ] * N ) ) ] = entries[ k ][ 2 ];
		v[ ( 2 * ( entries[ k ][ 0 ] + ( entries[ k ][ 1 ] * N ) ) ) + 1 ] = entries[ k ][ 3 ];
	}
	return A;
}

function eye( N ) {
	const e = [];
	let i;
	for ( i = 0; i < N; i++ ) {
		e.push( [ i, i, 1.0, 0.0 ] );
	}
	return cmat( N, e );
}

function copyMat( A ) {
	return new Complex128Array( reinterpret( A, 0 ).slice() );
}

/**
* Returns op(A)*B for NxN column-major matrices, with op(A) = A or A^H.
*/
function matmul( A, B, N, transA ) {
	const C = new Complex128Array( N * N );
	const av = reinterpret( A, 0 );
	const bv = reinterpret( B, 0 );
	const cv = reinterpret( C, 0 );
	let ar, ai, br, bi, ia, i, j, k;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			for ( k = 0; k < N; k++ ) {
				ia = ( transA ) ? 2 * ( k + ( i * N ) ) : 2 * ( i + ( k * N ) );
				ar = av[ ia ];
				ai = ( transA ) ? -av[ ia + 1 ] : av[ ia + 1 ];
				br = bv[ 2 * ( k + ( j * N ) ) ];
				bi = bv[ ( 2 * ( k + ( j * N ) ) ) + 1 ];
				cv[ 2 * ( i + ( j * N ) ) ] += ( ar * br ) - ( ai * bi );
				cv[ ( 2 * ( i + ( j * N ) ) ) + 1 ] += ( ar * bi ) + ( ai * br );
			}
		}
	}
	return C;
}

/**
* Returns A * B^H for NxN column-major matrices.
*/
function matmulH( A, B, N ) {
	const Bh = new Complex128Array( N * N );
	const bv = reinterpret( B, 0 );
	const hv = reinterpret( Bh, 0 );
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < N; i++ ) {
			hv[ 2 * ( i + ( j * N ) ) ] = bv[ 2 * ( j + ( i * N ) ) ];
			hv[ ( 2 * ( i + ( j * N ) ) ) + 1 ] = -bv[ ( 2 * ( j + ( i * N ) ) ) + 1 ];
		}
	}
	return matmul( A, Bh, N, false );
}

function maxAbs( A ) {
	const v = reinterpret( A, 0 );
	let m = 0.0;
	let i;
	for ( i = 0; i < v.length; i += 2 ) {
		m = Math.max( m, Math.hypot( v[ i ], v[ i + 1 ] ) );
	}
	return m;
}

function maxDiff( A, B ) {
	const av = reinterpret( A, 0 );
	const bv = reinterpret( B, 0 );
	let m = 0.0;
	let i;
	for ( i = 0; i < av.length; i += 2 ) {
		m = Math.max( m, Math.hypot( av[ i ] - bv[ i ], av[ i + 1 ] - bv[ i + 1 ] ) );
	}
	return m;
}

function el( A, N, i, j ) {
	const v = reinterpret( A, 0 );
	return [ v[ 2 * ( i + ( j * N ) ) ], v[ ( 2 * ( i + ( j * N ) ) ) + 1 ] ];
}

/**
* Runs zhgeqz on copies of H and T (column-major, unit row stride).
*/
function runQZ( job, compq, compz, N, ilo, ihi, H0, T0, Q0, Z0, fcn ) {
	const H = copyMat( H0 );
	const T = copyMat( T0 );
	const Q = ( Q0 ) ? copyMat( Q0 ) : new Complex128Array( N * N );
	const Z = ( Z0 ) ? copyMat( Z0 ) : new Complex128Array( N * N );
	const ALPHA = new Complex128Array( N );
	const BETA = new Complex128Array( N );
	const info = ( fcn || zhgeqz )( job, compq, compz, N, ilo, ihi, H, 1, N, 0, T, 1, N, 0, ALPHA, 1, 0, BETA, 1, 0, Q, 1, N, 0, Z, 1, N, 0, new Complex128Array( N ), 1, 0, new Float64Array( N ), 1, 0 );
	return {
		'info': info,
		'H': H,
		'T': T,
		'Q': Q,
		'Z': Z,
		'ALPHA': ALPHA,
		'BETA': BETA
	};
}

/**
* Asserts the generalized Schur decomposition properties of a `'schur'` run
* with `compq = compz = 'initialize'`: H0 = Q*S*Z^H, T0 = Q*P*Z^H, Q and Z
* unitary, S and P upper triangular, diag(P) real and nonnegative,
* ALPHA = diag(S), BETA = diag(P).
*/
function assertSchur( N, H0, T0, r, msg ) {
	const tolH = 1e-13 * N * Math.max( maxAbs( H0 ), 1.0 );
	const tolT = 1e-13 * N * Math.max( maxAbs( T0 ), 1.0 );
	const av = reinterpret( r.ALPHA, 0 );
	const bv = reinterpret( r.BETA, 0 );
	let e, i, j;
	assert.equal( r.info, 0, msg + ': info' );
	assert.ok( maxDiff( matmulH( matmul( r.Q, r.H, N, false ), r.Z, N ), H0 ) <= tolH, msg + ': H = Q*S*Z^H' );
	assert.ok( maxDiff( matmulH( matmul( r.Q, r.T, N, false ), r.Z, N ), T0 ) <= tolT, msg + ': T = Q*P*Z^H' );
	assert.ok( maxDiff( matmul( r.Q, r.Q, N, true ), eye( N ) ) <= 1e-13 * N, msg + ': Q unitary' );
	assert.ok( maxDiff( matmul( r.Z, r.Z, N, true ), eye( N ) ) <= 1e-13 * N, msg + ': Z unitary' );
	for ( j = 0; j < N; j++ ) {
		for ( i = j + 1; i < N; i++ ) {
			assert.deepEqual( el( r.H, N, i, j ), [ 0.0, 0.0 ], msg + ': S(' + i + ',' + j + ') = 0' );
			assert.deepEqual( el( r.T, N, i, j ), [ 0.0, 0.0 ], msg + ': P(' + i + ',' + j + ') = 0' );
		}
		e = el( r.T, N, j, j );
		assert.equal( e[ 1 ], 0.0, msg + ': P(' + j + ',' + j + ') real' );
		assert.ok( e[ 0 ] >= 0.0, msg + ': P(' + j + ',' + j + ') >= 0' );
		assert.deepEqual( [ bv[ 2 * j ], bv[ ( 2 * j ) + 1 ] ], e, msg + ': BETA(' + j + ')' );
		assert.deepEqual( [ av[ 2 * j ], av[ ( 2 * j ) + 1 ] ], el( r.H, N, j, j ), msg + ': ALPHA(' + j + ')' );
	}
}

/**
* Returns the generalized eigenvalues ALPHA/BETA (`null` for BETA = 0).
*/
function eigs( r, N ) {
	const av = reinterpret( r.ALPHA, 0 );
	const bv = reinterpret( r.BETA, 0 );
	const out = [];
	let d, i;
	for ( i = 0; i < N; i++ ) {
		d = ( bv[ 2 * i ] * bv[ 2 * i ] ) + ( bv[ ( 2 * i ) + 1 ] * bv[ ( 2 * i ) + 1 ] );
		if ( d === 0.0 ) {
			out.push( null );
		} else {
			out.push( [
				( ( av[ 2 * i ] * bv[ 2 * i ] ) + ( av[ ( 2 * i ) + 1 ] * bv[ ( 2 * i ) + 1 ] ) ) / d,
				( ( av[ ( 2 * i ) + 1 ] * bv[ 2 * i ] ) - ( av[ 2 * i ] * bv[ ( 2 * i ) + 1 ] ) ) / d
			] );
		}
	}
	return out;
}

/**
* Asserts two eigenvalue lists are equal as multisets (infinite = null).
*/
function assertSameEigs( a, b, tol, msg ) {
	const used = [];
	let best, bd, d, i, k;
	assert.equal( a.length, b.length, msg + ': count' );
	for ( i = 0; i < a.length; i++ ) {
		best = -1;
		bd = Infinity;
		for ( k = 0; k < b.length; k++ ) {
			if ( used[ k ] ) {
				continue;
			}
			if ( a[ i ] === null || b[ k ] === null ) {
				d = ( a[ i ] === b[ k ] ) ? 0.0 : Infinity;
			} else {
				d = Math.hypot( a[ i ][ 0 ] - b[ k ][ 0 ], a[ i ][ 1 ] - b[ k ][ 1 ] );
			}
			if ( d < bd ) {
				bd = d;
				best = k;
			}
		}
		assert.ok( best >= 0 && bd <= tol * Math.max( 1.0, ( a[ i ] ) ? Math.hypot( a[ i ][ 0 ], a[ i ][ 1 ] ) : 1.0 ), msg + ': eigenvalue ' + i + ' matched (dist ' + bd + ')' );
		used[ best ] = true;
	}
}

/**
* Runs the full property check for a pair: schur/initialize decomposition,
* schur/update equals Q0*(initialize result), and eigenvalues-only agrees.
*/
function assertQZProperties( N, ilo, ihi, H0, T0, msg ) {
	const Q0 = cmat( N, unitaryEntries( N ) );
	const Z0 = matmul( Q0, Q0, N, true );
	const rs = runQZ( 'schur', 'initialize', 'initialize', N, ilo, ihi, H0, T0 );
	const ru = runQZ( 'schur', 'update', 'update', N, ilo, ihi, H0, T0, Q0, Q0 );
	const re = runQZ( 'eigenvalues', 'none', 'none', N, ilo, ihi, H0, T0 );
	assertSchur( N, H0, T0, rs, msg );
	assert.equal( ru.info, 0, msg + ': update info' );
	assert.ok( maxDiff( ru.Q, matmul( Q0, rs.Q, N, false ) ) <= 1e-13 * N, msg + ': update Q = Q0*Q' );
	assert.ok( maxDiff( ru.Z, matmul( Q0, rs.Z, N, false ) ) <= 1e-13 * N, msg + ': update Z = Q0*Z' );
	assert.ok( maxDiff( Z0, eye( N ) ) <= 1e-14 * N, msg + ': Q0 unitary' );
	assert.equal( re.info, 0, msg + ': eigenvalues info' );
	assertSameEigs( eigs( re, N ), eigs( rs, N ), 1e-12, msg + ': eigenvalues job' );
	return rs;
}

/**
* Entries of a fixed unitary matrix: a product of a complex plane rotation
* on rows (0,1) and diagonal phases.
*/
function unitaryEntries( N ) {
	const c = 0.6;
	const s = 0.8;
	const e = [];
	let i;
	if ( N === 1 ) {
		return [ [ 0, 0, 0.0, 1.0 ] ];
	}
	e.push( [ 0, 0, c, 0.0 ] );
	e.push( [ 0, 1, 0.0, s ] );
	e.push( [ 1, 0, 0.0, s ] );
	e.push( [ 1, 1, c, 0.0 ] );
	for ( i = 2; i < N; i++ ) {
		e.push( [ i, i, Math.cos( i ), Math.sin( i ) ] );
	}
	return e;
}


// PROPERTY TESTS //

test( 'zhgeqz: cyclic permutation pair stalls the shift and takes exceptional shifts', function t() {
	// H = cyclic shift (unitary, eigenvalues the 5th roots of unity), T = I.
	// The Wilkinson shift's CTEMP is zero (H(ilast-1,ilast) = 0) and a zero
	// shift leaves a permutation unchanged, so convergence needs the
	// exceptional shifts taken every 10 iterations.
	const N = 5;
	const e = [ [ 0, N - 1, 1.0, 0.0 ] ];
	let rs, ev, p, k;
	for ( k = 1; k < N; k++ ) {
		e.push( [ k, k - 1, 1.0, 0.0 ] );
	}
	const H0 = cmat( N, e );
	const T0 = eye( N );
	rs = assertQZProperties( N, 0, N - 1, H0, T0, 'cyclic' );
	ev = eigs( rs, N );
	for ( k = 0; k < N; k++ ) {
		// Each eigenvalue is a 5th root of unity: lambda^5 = 1.
		p = cpow( ev[ k ], N );
		assert.ok( Math.hypot( p[ 0 ] - 1.0, p[ 1 ] ) <= 1e-11, 'lambda^5 = 1 for eigenvalue ' + k );
	}
});

function cpow( z, n ) {
	let r = [ 1.0, 0.0 ];
	let i;
	for ( i = 0; i < n; i++ ) {
		r = [ ( r[ 0 ] * z[ 0 ] ) - ( r[ 1 ] * z[ 1 ] ), ( r[ 0 ] * z[ 1 ] ) + ( r[ 1 ] * z[ 0 ] ) ];
	}
	return r;
}

test( 'zhgeqz: ilo/ihi sub-range with complex and zero T diagonals outside the active block', function t() {
	// Rows/cols outside ilo:ihi = 2:3 are already triangular. T(0,0) = T(5,5)
	// = 0 (infinite eigenvalues); T(1,1) and T(4,4) are complex, so their
	// columns are scaled to make the diagonal real and nonnegative.
	const N = 6;
	const H0 = cmat( N, [
		[ 0, 0, 1.0, 1.0 ], [ 0, 1, 0.5, 0.0 ], [ 0, 2, 0.3, -0.2 ], [ 0, 3, 0.1, 0.1 ], [ 0, 4, -0.4, 0.2 ], [ 0, 5, 0.2, 0.0 ],
		[ 1, 1, 2.0, -1.0 ], [ 1, 2, 0.7, 0.1 ], [ 1, 3, -0.3, 0.5 ], [ 1, 4, 0.2, 0.2 ], [ 1, 5, 0.6, -0.1 ],
		[ 2, 2, 3.0, 0.5 ], [ 2, 3, 1.0, -1.0 ], [ 2, 4, 0.4, 0.0 ], [ 2, 5, -0.2, 0.3 ],
		[ 3, 2, 1.5, 0.5 ], [ 3, 3, -1.0, 2.0 ], [ 3, 4, 0.5, 0.5 ], [ 3, 5, 0.1, -0.4 ],
		[ 4, 4, 2.0, -1.0 ], [ 4, 5, 0.3, 0.3 ],
		[ 5, 5, 1.5, 0.5 ]
	] );
	const T0 = cmat( N, [
		[ 0, 1, 0.2, 0.1 ], [ 0, 2, 0.5, 0.0 ], [ 0, 3, -0.1, 0.3 ], [ 0, 4, 0.2, 0.0 ], [ 0, 5, 0.1, 0.1 ],
		[ 1, 1, 0.5, -1.0 ], [ 1, 2, 0.3, 0.3 ], [ 1, 3, 0.2, -0.2 ], [ 1, 4, 0.0, 0.4 ], [ 1, 5, 0.3, 0.0 ],
		[ 2, 2, 2.0, 1.0 ], [ 2, 3, 0.5, 0.5 ], [ 2, 4, 0.1, 0.0 ], [ 2, 5, 0.2, -0.1 ],
		[ 3, 3, 1.0, -0.5 ], [ 3, 4, 0.3, 0.2 ], [ 3, 5, -0.2, 0.2 ],
		[ 4, 4, 1.0, 2.0 ], [ 4, 5, 0.4, 0.1 ]
	] );
	const rs = assertQZProperties( N, 2, 3, H0, T0, 'sub-range' );
	const ev = eigs( rs, N );
	assert.equal( ev[ 0 ], null, 'eigenvalue 0 infinite' );
	assert.equal( ev[ 5 ], null, 'eigenvalue 5 infinite' );
	assertSameEigs( [ ev[ 1 ], ev[ 4 ] ], [ cdiv( [ 2.0, -1.0 ], [ 0.5, -1.0 ] ), cdiv( [ 2.0, -1.0 ], [ 1.0, 2.0 ] ) ], 1e-14, 'outside eigenvalues' );
});

function cdiv( a, b ) {
	const d = ( b[ 0 ] * b[ 0 ] ) + ( b[ 1 ] * b[ 1 ] );
	return [ ( ( a[ 0 ] * b[ 0 ] ) + ( a[ 1 ] * b[ 1 ] ) ) / d, ( ( a[ 1 ] * b[ 0 ] ) - ( a[ 0 ] * b[ 1 ] ) ) / d ];
}

/**
* Builds a full-subdiagonal Hessenberg H and upper triangular T with the
* given T diagonal and H subdiagonal overrides.
*/
function hessTri( N, tdiag, hsub ) {
	const he = [];
	const te = [];
	let i, j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i <= Math.min( j + 1, N - 1 ); i++ ) {
			if ( i === j + 1 ) {
				he.push( [ i, j, ( hsub[ j ] === void 0 ) ? 1.0 + ( 0.25 * j ) : hsub[ j ], ( hsub[ j ] === void 0 ) ? 0.5 - ( 0.2 * j ) : 0.0 ] );
			} else {
				he.push( [ i, j, Math.cos( ( 3 * i ) + j + 1 ) + ( ( i === j ) ? 2.0 : 0.0 ), Math.sin( ( 2 * i ) - j ) ] );
			}
			if ( i <= j ) {
				if ( i === j ) {
					te.push( [ i, j, tdiag[ j ][ 0 ], tdiag[ j ][ 1 ] ] );
				} else {
					te.push( [ i, j, 0.5 * Math.sin( i + ( 2 * j ) ), 0.3 * Math.cos( i - j ) ] );
				}
			}
		}
	}
	return [ cmat( N, he ), cmat( N, te ) ];
}

test( 'zhgeqz: zero T(j,j) in the middle is chased to the bottom (infinite eigenvalue)', function t() {
	const N = 5;
	const p = hessTri( N, [ [ 2.0, 0.5 ], [ 0.0, 0.0 ], [ 1.5, -0.5 ], [ 1.0, 1.0 ], [ 3.0, 0.0 ] ], [] );
	const rs = assertQZProperties( N, 0, N - 1, p[ 0 ], p[ 1 ], 'chase' );
	const ev = eigs( rs, N );
	assert.equal( ev.filter( ( x ) => x === null ).length, 1, 'exactly one infinite eigenvalue' );
});

test( 'zhgeqz: zero T(0,0) and T(1,1) at the top split 1x1 blocks from the top', function t() {
	const N = 4;
	const p = hessTri( N, [ [ 0.0, 0.0 ], [ 0.0, 0.0 ], [ 1.5, -0.5 ], [ 1.0, 1.0 ] ], [] );
	const rs = assertQZProperties( N, 0, N - 1, p[ 0 ], p[ 1 ], 'top zeros' );
	const ev = eigs( rs, N );

	// T has rank 3 (T(0,1) != 0), so det(H - lambda*T) has degree 3: one
	// infinite eigenvalue.
	assert.equal( ev.filter( ( x ) => x === null ).length, 1, 'one infinite eigenvalue' );
});

test( 'zhgeqz: zero T(0,0) splits a 1x1 block, then a QZ step on the rest', function t() {
	const N = 4;
	const p = hessTri( N, [ [ 0.0, 0.0 ], [ 2.0, 0.0 ], [ 1.5, -0.5 ], [ 1.0, 1.0 ] ], [] );
	const rs = assertQZProperties( N, 0, N - 1, p[ 0 ], p[ 1 ], 'top zero' );
	assert.equal( eigs( rs, N ).filter( ( x ) => x === null ).length, 1, 'one infinite eigenvalue' );
});

test( 'zhgeqz: top split whose rotation zeroes T(ilast,ilast) falls through to the T(ilast,ilast)=0 deflation', function t() {
	// T(0,0) = 0 and T(0,1) = T(1,1): the rotation that zeroes H(1,0) (from
	// H(0,0) = H(1,0)) also annihilates T(1,1), so both eigenvalues are infinite.
	const N = 2;
	const H0 = cmat( N, [ [ 0, 0, 1.0, 0.0 ], [ 1, 0, 1.0, 0.0 ], [ 0, 1, 2.0, 1.0 ], [ 1, 1, -1.0, 0.5 ] ] );
	const T0 = cmat( N, [ [ 0, 1, 1.0, 0.0 ], [ 1, 1, 1.0, 0.0 ] ] );
	const rs = assertQZProperties( N, 0, N - 1, H0, T0, 'both infinite' );
	assert.deepEqual( eigs( rs, N ), [ null, null ], 'both eigenvalues infinite' );
});

test( 'zhgeqz: zero T(j,j) with two consecutive small subdiagonals splits at j', function t() {
	// H(1,0)*H(2,1) = 1e-18 is negligible relative to H(1,1)*atol, though
	// neither subdiagonal is negligible on its own.
	const N = 4;
	const p = hessTri( N, [ [ 2.0, 0.5 ], [ 0.0, 0.0 ], [ 1.5, -0.5 ], [ 1.0, 1.0 ] ], [ 1e-9, 1e-9 ] );
	const rs = assertQZProperties( N, 0, N - 1, p[ 0 ], p[ 1 ], 'small subdiags' );
	assert.equal( eigs( rs, N ).filter( ( x ) => x === null ).length, 1, 'one infinite eigenvalue' );
});

test( 'zhgeqz: a zero interior subdiagonal splits the pair into independent blocks', function t() {
	const N = 5;
	const p = hessTri( N, [ [ 2.0, 0.5 ], [ 1.0, -1.0 ], [ 1.5, -0.5 ], [ 1.0, 1.0 ], [ 3.0, 0.0 ] ], [ void 0, 0.0 ] );
	const rs = assertQZProperties( N, 0, N - 1, p[ 0 ], p[ 1 ], 'split' );
	assert.equal( eigs( rs, N ).filter( ( x ) => x === null ).length, 0, 'all eigenvalues finite' );
});

test( 'zhgeqz: iteration limit reached returns info = ilast (base, MAXIT overridden)', async function t() {
	// ZHGEQZ: INFO = 1..N means the QZ iteration did not converge; ALPHA(i),
	// BETA(i) for i = INFO+1..N are still correct. With no iterations allowed
	// the active block ilo:ihi = 0:2 is never reduced, so INFO = ihi + 1 = 3.
	const mod = await importWithConstants( new URL( './../lib/base.js', import.meta.url ), { 'maxit': 0 } );
	const N = 4;
	const p = hessTri( N, [ [ 2.0, 0.5 ], [ 1.0, -1.0 ], [ 1.5, -0.5 ], [ 1.0, 2.0 ] ], [ void 0, void 0, 0.0 ] );
	const r = runQZ( 'schur', 'initialize', 'initialize', N, 0, 2, p[ 0 ], p[ 1 ], null, null, mod.default );
	const ev = eigs( r, N );
	assert.equal( r.info, 3, 'info' );
	assert.deepEqual( el( r.T, N, 3, 3 ), [ Math.hypot( 1.0, 2.0 ), 0.0 ], 'T(3,3) made real and nonnegative' );
	assertSameEigs( [ ev[ 3 ] ], [ cdiv( el( p[ 0 ], N, 3, 3 ), [ 1.0, 2.0 ] ) ], 1e-14, 'eigenvalue 4 correct' );
	assert.ok( maxDiff( matmulH( matmul( r.Q, r.H, N, false ), r.Z, N ), p[ 0 ] ) <= 1e-13 * N * maxAbs( p[ 0 ] ), 'H = Q*H*Z^H still holds' );
	assert.ok( maxDiff( matmulH( matmul( r.Q, r.T, N, false ), r.Z, N ), p[ 1 ] ) <= 1e-13 * N * maxAbs( p[ 1 ] ), 'T = Q*T*Z^H still holds' );
	assert.deepEqual( el( r.H, N, 1, 0 ), el( p[ 0 ], N, 1, 0 ), 'active block not reduced' );
});

test( 'zhgeqz: slowly converging cyclic pair needs a second exceptional shift (iteration 20)', function t() {
	// Cyclic H with H(3,2) = 1e-6: all eigenvalues have modulus 1e-6^(1/4)
	// and zero diagonal, so neither the Wilkinson shift nor the first
	// exceptional shift (~1e-6) makes progress; the 20th iteration takes the
	// H(ilast,ilast)/T(ilast,ilast) exceptional shift.
	const N = 4;
	const H0 = cmat( N, [ [ 0, 3, 1.0, 0.0 ], [ 1, 0, 1.0, 0.0 ], [ 2, 1, 1.0, 0.0 ], [ 3, 2, 1e-6, 0.0 ] ] );
	const rs = assertQZProperties( N, 0, N - 1, H0, eye( N ), 'cyclic 1e-6' );
	const ev = eigs( rs, N );
	let p, k;
	for ( k = 0; k < N; k++ ) {
		// lambda^4 = det(H)/det(T) up to sign: lambda^4 = 1e-6.
		p = cpow( ev[ k ], N );
		assert.ok( Math.hypot( p[ 0 ] - 1e-6, p[ 1 ] ) <= 1e-17, 'lambda^4 = 1e-6 for eigenvalue ' + k );
	}
});

test( 'zhgeqz: zero T(0,0) of a 2x2 pair: the top split reaches ilast and deflates', function t() {
	const N = 2;
	const p = hessTri( N, [ [ 0.0, 0.0 ], [ 1.5, -0.5 ] ], [] );
	const rs = assertQZProperties( N, 0, N - 1, p[ 0 ], p[ 1 ], 'top zero 2x2' );
	const ev = eigs( rs, N );
	assert.equal( ev.filter( ( x ) => x === null ).length, 1, 'one infinite eigenvalue' );

	// The finite eigenvalue solves det(H - lambda*T) = 0, which is linear here.
	assertSameEigs( ev.filter( ( x ) => x !== null ), [ finite2x2( p[ 0 ], p[ 1 ] ) ], 1e-13, 'finite eigenvalue' );
});

/**
* Root of det(H - lambda*T) = 0 for a 2x2 pair with T(0,0) = 0:
* -lambda*T(1,1)*H00 + lambda*T(0,1)*H10 + (H00*H11 - H01*H10) = 0.
*/
function finite2x2( H, T ) {
	const N = 2;
	const h00 = el( H, N, 0, 0 );
	const h01 = el( H, N, 0, 1 );
	const h10 = el( H, N, 1, 0 );
	const h11 = el( H, N, 1, 1 );
	const t01 = el( T, N, 0, 1 );
	const t11 = el( T, N, 1, 1 );
	const det = csub( cmul( h00, h11 ), cmul( h01, h10 ) );
	const lin = csub( cmul( t11, h00 ), cmul( t01, h10 ) );
	return cdiv( det, lin );
}

function cmul( a, b ) {
	return [ ( a[ 0 ] * b[ 0 ] ) - ( a[ 1 ] * b[ 1 ] ), ( a[ 0 ] * b[ 1 ] ) + ( a[ 1 ] * b[ 0 ] ) ];
}

function csub( a, b ) {
	return [ a[ 0 ] - b[ 0 ], a[ 1 ] - b[ 1 ] ];
}

/**
* Returns a copy of a Complex128Array with every entry multiplied by `f`.
*/
function scaleMat( A, f ) {
	const v = reinterpret( A, 0 ).slice();
	let i;
	for ( i = 0; i < v.length; i++ ) {
		v[ i ] *= f;
	}
	return new Complex128Array( v );
}

test( 'zhgeqz: a pencil at a scale of 2^-600 gives the same Schur form and eigenvalues (ticket 0142)', function t() {
	// |z| must be a scaled modulus (Fortran ABS), not sqrt(re^2 + im^2):
	// At 2^-600 every square underflows to 0, so the unscaled modulus in
	// CABS and in the complex square root of the shift returned 0.
	const N = 4;
	const s = Math.pow( 2, -600 );
	const p = hessTri( N, [ [ 1.0, 0.0 ], [ 1.5, 0.3 ], [ 2.0, 0.6 ], [ 2.5, 0.9 ] ], [] );
	const H0 = scaleMat( p[ 0 ], s );
	const T0 = scaleMat( p[ 1 ], s );
	const r1 = runQZ( 'schur', 'initialize', 'initialize', N, 0, N - 1, p[ 0 ], p[ 1 ] );
	const rs = runQZ( 'schur', 'initialize', 'initialize', N, 0, N - 1, H0, T0 );
	let k;
	assert.equal( r1.info, 0, 'unscaled info' );
	assert.equal( rs.info, 0, 'scaled info' );
	for ( k of [ 'H', 'T', 'Q', 'Z', 'ALPHA', 'BETA' ] ) {
		assert.ok( reinterpret( rs[ k ], 0 ).every( Number.isFinite ), k + ' finite' );
	}
	assert.ok( maxDiff( matmulH( matmul( rs.Q, rs.H, N, false ), rs.Z, N ), H0 ) <= 1e-13 * N * maxAbs( H0 ), 'H = Q*S*Z^H' );
	assert.ok( maxDiff( matmulH( matmul( rs.Q, rs.T, N, false ), rs.Z, N ), T0 ) <= 1e-13 * N * maxAbs( T0 ), 'T = Q*P*Z^H' );
	assert.ok( maxDiff( matmul( rs.Q, rs.Q, N, true ), eye( N ) ) <= 1e-13 * N, 'Q unitary' );
	assert.ok( maxDiff( matmul( rs.Z, rs.Z, N, true ), eye( N ) ) <= 1e-13 * N, 'Z unitary' );

	// ALPHA and BETA are O(s): rescale exactly by 1/s before forming the ratios.
	assertSameEigs( eigs( { 'ALPHA': scaleMat( rs.ALPHA, 1.0 / s ), 'BETA': scaleMat( rs.BETA, 1.0 / s ) }, N ), eigs( r1, N ), 1e-12, 'eigenvalues match the unscaled pencil' );
});

/**
* Runs a `'schur'` case with `compq = compz = 'initialize'` and compares every output with the reference, to `tol` times the largest magnitude in that output (a column, ALPHA or BETA).
*
* @private
* @param {Object} tc - fixture
* @param {NonNegativeInteger} N - order
* @param {Array} hEntries - nonzero entries of H as `[ i, j, re, im ]` (0-based)
* @param {Array} tEntries - nonzero entries of T as `[ i, j, re, im ]` (0-based)
* @param {number} tol - tolerance
*/
function assertSchurMatches( tc, N, hEntries, tEntries, tol ) {
	const r = runQZ( 'schur', 'initialize', 'initialize', N, 0, N - 1, cmat( N, hEntries ), cmat( N, tEntries ) );
	const mats = { 'H': r.H, 'T': r.T, 'Q': r.Q, 'Z': r.Z };
	const got = {
		'alpha': Array.from( reinterpret( r.ALPHA, 0 ) ),
		'beta': Array.from( reinterpret( r.BETA, 0 ) )
	};
	let scale, err, k, j, i;
	assert.equal( r.info, tc.info, tc.name + ' info' );
	for ( k in mats ) {
		for ( j = 0; j < N; j++ ) {
			got[ k + '_col' + ( j + 1 ) ] = getCol( { 'data': mats[ k ], 's1': 1, 's2': N, 'offset': 0 }, N, j );
		}
	}
	for ( k in got ) {
		assert.equal( got[ k ].length, tc[ k ].length, tc.name + ' ' + k + ' length' );
		scale = maxAbs( new Complex128Array( tc[ k ] ) );
		scale = ( scale === 0.0 ) ? 1.0 : scale;
		for ( i = 0; i < got[ k ].length; i++ ) {
			err = Math.abs( got[ k ][ i ] - tc[ k ][ i ] ) / scale;
			assert.ok( err <= tol, tc.name + ' ' + k + '[' + i + ']: expected ' + tc[ k ][ i ] + ', got ' + got[ k ][ i ] );
		}
	}
}

test( 'zhgeqz: the exceptional shift at iteration 20, ESHIFT += (ASCALE*H(ILAST,ILAST))/(BSCALE*T(ILAST,ILAST)), matches the reference', function t() {
	// A 5x5 pair (H a real pattern times 0.8+0.6i) that goes 22 iterations without a deflation; the shift taken at iteration 20 moves T, Q and Z by about 1e-3:
	assertSchurMatches( exceptional_shift_5x5, 5, [
		[ 0, 0, 0.4, 0.3 ], [ 1, 0, 1.2, 0.9 ],
		[ 0, 1, -0.8, -0.6 ], [ 1, 1, 0.4, 0.3 ], [ 2, 1, 0.4, 0.3 ],
		[ 1, 2, 0.4, 0.3 ], [ 3, 2, 1.6, 1.2 ],
		[ 1, 3, -0.4, -0.3 ], [ 2, 3, 0.4, 0.3 ], [ 3, 3, -0.4, -0.3 ], [ 4, 3, -0.8, -0.6 ],
		[ 0, 4, 1.2, 0.9 ], [ 1, 4, 0.8, 0.6 ], [ 2, 4, 0.8, 0.6 ], [ 4, 4, 0.8, 0.6 ]
	], [
		[ 0, 0, -0.5, 0.0 ],
		[ 0, 1, 1.5, 0.0 ], [ 1, 1, -0.5, 0.0 ],
		[ 0, 2, -1.0, 0.0 ], [ 1, 2, 2.0, 0.0 ], [ 2, 2, 0.5, 0.0 ],
		[ 0, 3, -1.0, 0.0 ], [ 2, 3, 2.0, 0.0 ], [ 3, 3, 0.5, 0.0 ]
	], 1.0e-10 );
});

test( 'zhgeqz: the shift\'s sign test on X/TEMP2 (not X/TEMP) matches the reference', function t() {
	// TEMP > TEMP2 here, so X/TEMP and X/TEMP2 weight the real and imaginary parts differently; the wrong sign gives another Schur form:
	assertSchurMatches( shift_sign_3x3, 3, [
		[ 0, 0, 1.2, 0.8 ], [ 1, 0, -2.0, 1.3 ],
		[ 0, 1, -0.8, -1.1 ], [ 1, 1, 1.2, 1.1 ], [ 2, 1, 1.2, -0.9 ],
		[ 0, 2, -0.7, -0.8 ], [ 1, 2, -1.1, -1.3 ], [ 2, 2, -0.8, -0.5 ]
	], [
		[ 0, 0, -0.6, 1.6 ],
		[ 0, 1, 0.2, -0.7 ], [ 1, 1, -0.8, -2.0 ],
		[ 0, 2, -2.0, 0.4 ], [ 1, 2, -1.8, -1.3 ], [ 2, 2, -1.1, -1.1 ]
	], 1.0e-13 );
	assertSchurMatches( shift_sign_2x2, 2, [
		[ 0, 0, 1.1, 1.1 ], [ 1, 0, -0.8, -0.9 ], [ 0, 1, -0.7, 0.3 ], [ 1, 1, -0.8, 0.3 ]
	], [
		[ 0, 0, -0.7, 1.1 ], [ 0, 1, -1.0, -0.6 ], [ 1, 1, -0.7, -1.7 ]
	], 1.0e-13 );
});

/**
* Returns the IEEE-754 bit patterns of an array of doubles as 16-digit uppercase hex strings (as gfortran's `Z16.16` prints them).
*
* @private
* @param {Array} arr - doubles
* @returns {Array} hex strings
*/
function hexBits( arr ) {
	const f = new Float64Array( 1 );
	const u = new BigUint64Array( f.buffer );
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		f[ 0 ] = arr[ i ];
		out.push( u[ 0 ].toString( 16 ).toUpperCase().padStart( 16, '0' ) );
	}
	return out;
}

/**
* Runs a `'schur'` case with `compq = compz = 'initialize'` and compares every output with the reference bit for bit (the fixture holds hex bit patterns, so -0 survives).
*
* @private
* @param {Object} tc - fixture
* @param {NonNegativeInteger} N - order
* @param {Array} hEntries - nonzero entries of H as `[ i, j, re, im ]` (0-based)
* @param {Array} tEntries - nonzero entries of T as `[ i, j, re, im ]` (0-based)
*/
function assertSchurBits( tc, N, hEntries, tEntries ) {
	const r = runQZ( 'schur', 'initialize', 'initialize', N, 0, N - 1, cmat( N, hEntries ), cmat( N, tEntries ) );
	const mats = { 'H': r.H, 'T': r.T, 'Q': r.Q, 'Z': r.Z };
	const got = {
		'alpha': Array.from( reinterpret( r.ALPHA, 0 ) ),
		'beta': Array.from( reinterpret( r.BETA, 0 ) )
	};
	let k, j;
	assert.equal( r.info, tc.info, tc.name + ' info' );
	for ( k in mats ) {
		for ( j = 0; j < N; j++ ) {
			got[ k + '_col' + ( j + 1 ) ] = getCol( { 'data': mats[ k ], 's1': 1, 's2': N, 'offset': 0 }, N, j );
		}
	}
	for ( k in got ) {
		assert.deepEqual( hexBits( got[ k ] ), tc[ k ], tc.name + ' ' + k );
	}
}

// The complex-by-real divisions X/TEMP and CTEMP/TEMP are componentwise outside the reference-exact mode, which changes the sign of the zero that reaches the SQRT: reference-exact mode only (ticket 0152).
test( 'zhgeqz: SQRT of a negative real with a -0 imaginary part follows the sign of the zero, as gfortran does (ticket 0149)', { 'skip': EXACT_ONLY }, function t() {
	// A real pencil whose only negative zero is the imaginary part of T(0,0) = (-4,-0): AD21 = H(1,0)/T(0,0) and the argument of Y = TEMP*SQRT( (X/TEMP)**2+(CTEMP/TEMP)**2 ) are then negative reals with a -0 imaginary part, SQRT((-a,-0)) = (0,-sqrt(a)), and that picks which conjugate eigenvalue deflates first. A SQRT that ignores the zero's sign returns the conjugate Schur form:
	assertSchurBits( sqrt_signed_zero_2x2, 2, [
		[ 0, 0, 2.0, 0.0 ], [ 1, 0, 1.0, 0.0 ], [ 0, 1, -1.0, 0.0 ], [ 1, 1, -2.0, 0.0 ]
	], [
		[ 0, 0, -4.0, -0.0 ], [ 0, 1, 4.0, 0.0 ], [ 1, 1, 4.0, 0.0 ]
	] );
});

test( 'zhgeqz: the QZ sweep\'s inline rotations sum their complex products in the reference\'s order, bit for bit (ticket 0152)', function t() {
	// C*H(J,JC) + S*H(J+1,JC) is ( C*H(J,JC) ) + ( S*H(J+1,JC) ), each a complex product; summing the four real terms in another order rounds differently in the last bit:
	assertSchurBits( mixed_arith_complex_2x2, 2, [
		[ 0, 0, -2.0, -4.0 ], [ 1, 0, 2.0, -3.0 ], [ 0, 1, 1.0, 0.5 ], [ 1, 1, 2.0, -4.0 ]
	], [
		[ 0, 0, 2.0, -1.0 ], [ 0, 1, -3.0, -4.0 ], [ 1, 1, -0.5, 2.0 ]
	] );
});

// Componentwise, the signed zeros reach the shift's SQRT and give the conjugate Schur form: reference-exact mode only.
test( 'zhgeqz: a real times a complex is a full complex multiply by (r, +0), as gfortran does, so signed zeros reach the shift\'s SQRT as in the reference (ticket 0152)', { 'skip': EXACT_ONLY }, function t() {
	// ASCALE*(x,-0) has imaginary part x*0 + (-0)*ASCALE = +0 for x > 0, and -DCONJG(S)*H is -( DCONJG(S)*H ); with a componentwise multiply the signs of these zeros differ and the shift's SQRT takes the other branch, giving the conjugate Schur form:
	assertSchurBits( mixed_arith_signed_zero_2x2, 2, [
		[ 0, 0, 1.0, -0.0 ], [ 1, 0, -0.5, -0.0 ], [ 0, 1, -4.0, 0.0 ], [ 1, 1, -2.0, 0.0 ]
	], [
		[ 0, 0, 0.5, -0.0 ], [ 0, 1, -0.5, -0.0 ], [ 1, 1, -1.0, -0.0 ]
	] );
});

test( 'zhgeqz: two consecutive small subdiagonals above a zero T(j,j) scale H(j,j-1) by C (ILAZR2), bit for bit', function t() {
	// T(1,1) = 0 and |H(1,0)|*|H(2,1)| <= |H(1,1)|*ATOL: the zero is split off from the top and H(JCH,JCH-1) = H(JCH,JCH-1)*C; the reduced H(1,0) feeds the later iterations:
	assertSchurBits( ilazr2_scale_3x3, 3, [
		[ 0, 0, -2.0, -3.0 ], [ 1, 0, 1e-12, -1e-12 ],
		[ 0, 1, -1.0, -2.0 ], [ 1, 1, 1.0, -3.0 ], [ 2, 1, 1e-7, -2e-7 ],
		[ 0, 2, 0.5, -2.0 ], [ 1, 2, -0.5, 0.5 ], [ 2, 2, -0.5, 1.0 ]
	], [
		[ 0, 0, -3.0, 1.0 ],
		[ 0, 1, 1.0, 2.0 ], [ 1, 1, 0.0, -0.0 ],
		[ 0, 2, -2.0, 1.0 ], [ 1, 2, 3.0, -3.0 ], [ 2, 2, 3.0, -2.0 ]
	] );
});

test( 'zhgeqz: the exceptional shifts at iterations 10 and 20 match the reference bit for bit', function t() {
	// The exceptional_shift_5x5 pencil: ESHIFT += (ASCALE*H(ILAST,ILAST-1))/(BSCALE*T(ILAST-1,ILAST-1)) at IITER = 10 and the H(ILAST,ILAST)/T(ILAST,ILAST) arm at IITER = 20; a shift read from the wrong element moves the outputs at least in the last bits:
	assertSchurBits( exceptional_shift_5x5_bits, 5, [
		[ 0, 0, 0.4, 0.3 ], [ 1, 0, 1.2, 0.9 ],
		[ 0, 1, -0.8, -0.6 ], [ 1, 1, 0.4, 0.3 ], [ 2, 1, 0.4, 0.3 ],
		[ 1, 2, 0.4, 0.3 ], [ 3, 2, 1.6, 1.2 ],
		[ 1, 3, -0.4, -0.3 ], [ 2, 3, 0.4, 0.3 ], [ 3, 3, -0.4, -0.3 ], [ 4, 3, -0.8, -0.6 ],
		[ 0, 4, 1.2, 0.9 ], [ 1, 4, 0.8, 0.6 ], [ 2, 4, 0.8, 0.6 ], [ 4, 4, 0.8, 0.6 ]
	], [
		[ 0, 0, -0.5, 0.0 ],
		[ 0, 1, 1.5, 0.0 ], [ 1, 1, -0.5, 0.0 ],
		[ 0, 2, -1.0, 0.0 ], [ 1, 2, 2.0, 0.0 ], [ 2, 2, 0.5, 0.0 ],
		[ 0, 3, -1.0, 0.0 ], [ 2, 3, 2.0, 0.0 ], [ 3, 3, 0.5, 0.0 ]
	] );
});

test( 'zhgeqz: ABS1( H(ILAST,ILAST-1) ) equal to MAX( SAFMIN, ULP*(...) ) deflates, bit for bit (ticket 0058)', function t() {
	// H(2,1) = SAFMIN with H(1,1) = H(2,2) = 0: the threshold is MAX( SAFMIN, 0 ) = SAFMIN and the .LE. test deflates; a strict test would iterate on the block instead:
	assertSchurBits( deflate_ilast_tie, 3, [
		[ 0, 0, 1.0, 0.5 ], [ 1, 0, 1.0, -1.0 ],
		[ 0, 1, 1.0, 0.0 ], [ 2, 1, FLOAT64_SMALLEST_NORMAL, 0.0 ],
		[ 0, 2, 1.0, 1.0 ], [ 1, 2, 1.0, 0.0 ]
	], [
		[ 0, 0, 1.0, 0.0 ],
		[ 0, 1, 0.5, 0.0 ], [ 1, 1, 1.0, 0.0 ],
		[ 0, 2, 0.25, 0.0 ], [ 1, 2, 0.5, 0.0 ], [ 2, 2, 1.0, 0.0 ]
	] );
});

test( 'zhgeqz: an interior ABS1( H(J,J-1) ) equal to MAX( SAFMIN, ULP*(...) ) splits the block, bit for bit (ticket 0058)', function t() {
	// H(2,1) = SAFMIN with H(1,1) = H(2,2) = 0 inside the DO 40 scan: the .LE. test splits there, so the sweep starts at row 2:
	assertSchurBits( deflate_interior_tie, 4, [
		[ 0, 0, 1.0, 1.0 ], [ 1, 0, 2.0, -1.0 ],
		[ 0, 1, 2.0, -3.0 ], [ 2, 1, FLOAT64_SMALLEST_NORMAL, 0.0 ],
		[ 0, 2, -1.0, 3.0 ], [ 1, 2, 0.0, 3.0 ], [ 3, 2, 3.0, -1.0 ],
		[ 0, 3, 1.0, 2.0 ], [ 1, 3, 0.0, 1.0 ], [ 3, 3, 3.0, -1.0 ]
	], [
		[ 0, 0, 4.0, 0.0 ],
		[ 0, 1, 2.0, -3.0 ], [ 1, 1, 3.0, 0.0 ],
		[ 0, 2, 0.0, -2.0 ], [ 1, 2, -2.0, 1.0 ], [ 2, 2, 3.0, 0.0 ],
		[ 0, 3, 2.0, 1.0 ], [ 1, 3, 0.0, -1.0 ], [ 2, 3, 3.0, 0.0 ], [ 3, 3, 3.0, 0.0 ]
	] );
});

test( 'zhgeqz: base.js at N = 0 sets WORK[offsetWork] to 1, as the reference sets WORK(1)', function t() {
	const tc = n_eq_0;
	const WORK = new Complex128Array( 3 );
	const wv = reinterpret( WORK, 0 );
	wv.fill( -7.0 );
	const e = new Complex128Array( 0 );
	const info = base( 'eigenvalues', 'none', 'none', 0, 0, -1, e, 1, 1, 0, e, 1, 1, 0, e, 1, 0, e, 1, 0, e, 1, 1, 0, e, 1, 1, 0, WORK, 1, 1, new Float64Array( 1 ), 1, 0 );
	assert.equal( info, tc.info );
	assert.deepStrictEqual( Array.from( wv ), [ -7.0, -7.0, tc.work1, 0.0, -7.0, -7.0 ] );
});
