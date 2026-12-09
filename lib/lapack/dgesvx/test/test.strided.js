// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgesvx from './../lib/strided.js';

// FIXTURES //

import fact_n_trans_n from './fixtures/fact_n_trans_n.json' with { type: 'json' };
import fact_n_trans_t from './fixtures/fact_n_trans_t.json' with { type: 'json' };
import fact_e from './fixtures/fact_e.json' with { type: 'json' };
import fact_f from './fixtures/fact_f.json' with { type: 'json' };
import singular from './fixtures/singular.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import fact_e_trans_t from './fixtures/fact_e_trans_t.json' with { type: 'json' };
import fact_f_equed_b_trans_n from './fixtures/fact_f_equed_b_trans_n.json' with { type: 'json' };
import fact_f_equed_b_trans_t from './fixtures/fact_f_equed_b_trans_t.json' with { type: 'json' };
import bad_scale_row_zero from './fixtures/bad_scale_row_zero.json' with { type: 'json' };
import bad_scale_row_negative from './fixtures/bad_scale_row_negative.json' with { type: 'json' };
import bad_scale_col_zero from './fixtures/bad_scale_col_zero.json' with { type: 'json' };
import bad_scale_col_negative from './fixtures/bad_scale_col_negative.json' with { type: 'json' };
import bad_scale_both from './fixtures/bad_scale_both.json' with { type: 'json' };
import nrhs_zero from './fixtures/nrhs_zero.json' with { type: 'json' };
import nrhs_zero_equil from './fixtures/nrhs_zero_equil.json' with { type: 'json' };
import n_zero_nrhs2 from './fixtures/n_zero_nrhs2.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// Standard 3x3 diag-dominant test matrix (col-major)
function testA() {
	return new Float64Array( [ 4.0, 1.0, 1.0, 1.0, 3.0, 1.0, 1.0, 1.0, 2.0 ] );
}

// TESTS //

test( 'dgesvx: FACT=N, TRANS=N, 3x3 well-conditioned, 1 RHS', function t() {
	const rcond = new Float64Array( 1 );
	const tc = fact_n_trans_n;
	const A = testA();
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const B = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 12 );
	const IWORK = new Int32Array( 3 );

	const equed = [ 'none' ];
	const info = dgesvx( 'not-factored', 'no-transpose', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( X, tc.x, 1e-12, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-10, 'rcond' );
	assertClose( WORK[ 0 ], tc.rpvgrw, 1e-14, 'rpvgrw' );
});

test( 'dgesvx: FACT=N, TRANS=T, 3x3 well-conditioned', function t() {
	const rcond = new Float64Array( 1 );
	const tc = fact_n_trans_t;
	const A = testA();
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const B = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 12 );
	const IWORK = new Int32Array( 3 );

	const equed = [ 'none' ];
	const info = dgesvx( 'not-factored', 'transpose', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( X, tc.x, 1e-12, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-10, 'rcond' );
});

test( 'dgesvx: FACT=E, equilibrate poorly-scaled matrix', function t() {
	const rcond = new Float64Array( 1 );
	const tc = fact_e;
	const A = new Float64Array( [ 1e6, 1.0, 1.0, 1.0, 1e-3, 1.0, 1.0, 1.0, 1e3 ] );
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const B = new Float64Array( [ 1e6 + 2.0, 2.001, 1.002e3 ] );
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 12 );
	const IWORK = new Int32Array( 3 );

	const equed = [ 'none' ];
	const info = dgesvx( 'equilibrate', 'no-transpose', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( X, tc.x, 1e-8, 'x' );
});

test( 'dgesvx: FACT=F, pre-factored matrix', function t() {
	const rcond = new Float64Array( 1 );
	const rcondOut = new Float64Array( 1 );
	const tc = fact_f;

	// First factor A via FACT='N'
	let A = testA();
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	let B = new Float64Array( [ 6.0, 5.0, 4.0 ] );
	let X = new Float64Array( 3 );
	let FERR = new Float64Array( 1 );
	let BERR = new Float64Array( 1 );
	let WORK = new Float64Array( 12 );
	let IWORK = new Int32Array( 3 );
	const equed = [ 'none' ];
	dgesvx( 'not-factored', 'no-transpose', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

	// Now use FACT='F' with the factored AF and IPIV
	A = testA();
	B = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	X = new Float64Array( 3 );
	FERR = new Float64Array( 1 );
	BERR = new Float64Array( 1 );
	WORK = new Float64Array( 12 );
	IWORK = new Int32Array( 3 );
	const equed2 = [ 'none' ];
	const info = dgesvx( 'factored', 'no-transpose', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed2, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcondOut, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

	assert.equal( info, tc.info );
	assert.equal( equed2[ 0 ], tc.equed );
	assertArrayClose( X, tc.x, 1e-12, 'x' );
	assertClose( rcondOut[ 0 ], tc.rcond, 1e-10, 'rcond' );
});

test( 'dgesvx: singular matrix returns info > 0', function t() {
	const rcond = new Float64Array( 1 );
	const tc = singular;
	// All rows identical → rank 1
	const A = new Float64Array( [ 1.0, 2.0, 3.0, 1.0, 2.0, 3.0, 1.0, 2.0, 3.0 ] );
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const B = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 12 );
	const IWORK = new Int32Array( 3 );

	const equed = [ 'none' ];
	const info = dgesvx( 'not-factored', 'no-transpose', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

	// Info should be > 0 (singular), possibly different exact value due to pivoting
	assert.ok( info > 0, 'info should be > 0 for singular matrix, got ' + info );
	assert.equal( rcond[ 0 ], tc.rcond );
});

test( 'dgesvx: N=0 quick return', function t() {
	const rcond = new Float64Array( 1 );
	const WORK = new Float64Array( 1 );
	const IWORK = new Int32Array( 0 );
	const equed = [ 'none' ];
	const info = dgesvx( 'not-factored', 'no-transpose', 0, 1, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 1, 0, new Int32Array( 0 ), 1, 0, equed, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 1, 0, rcond, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, 0 );
});

test( 'dgesvx: multiple RHS (nrhs=2)', function t() {
	const rcond = new Float64Array( 1 );
	const tc = multi_rhs;
	const A = testA();
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	// b col1=[1,2,3], col2=[6,5,4] (column-major)
	const B = new Float64Array( [ 1.0, 2.0, 3.0, 6.0, 5.0, 4.0 ] );
	const X = new Float64Array( 6 );
	const FERR = new Float64Array( 2 );
	const BERR = new Float64Array( 2 );
	const WORK = new Float64Array( 12 );
	const IWORK = new Int32Array( 3 );

	const equed = [ 'none' ];
	const info = dgesvx( 'not-factored', 'no-transpose', 3, 2, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

	assert.equal( info, tc.info );
	assertArrayClose( X, tc.x, 1e-12, 'x' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-10, 'rcond' );
});

test( 'dgesvx: FACT=E, TRANS=T', function t() {
	const rcond = new Float64Array( 1 );
	const tc = fact_e_trans_t;
	const A = new Float64Array( [ 1e6, 1.0, 1.0, 1.0, 1e-3, 1.0, 1.0, 1.0, 1e3 ] );
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const B = new Float64Array( [ 1e6 + 2.0, 2.001, 1.002e3 ] );
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 12 );
	const IWORK = new Int32Array( 3 );

	const equed = [ 'none' ];
	const info = dgesvx( 'equilibrate', 'transpose', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], tc.equed );
	assertArrayClose( X, tc.x, 1e-8, 'x' );
});

test( 'dgesvx: verifies A*x = b mathematically for FACT=N', function t() {
	const rcond = new Float64Array( 1 );
	// Verify solution accuracy by computing A*x - b
	const A = testA();
	const Acopy = new Float64Array( A );
	const AF = new Float64Array( 9 );
	const IPIV = new Int32Array( 3 );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	const B = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	const X = new Float64Array( 3 );
	const FERR = new Float64Array( 1 );
	const BERR = new Float64Array( 1 );
	const WORK = new Float64Array( 12 );
	const IWORK = new Int32Array( 3 );
	let residual, i, j;

	const equed = [ 'none' ];
	dgesvx( 'not-factored', 'no-transpose', 3, 1, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

	// Compute residual = Acopy * X - B_original
	const Borig = new Float64Array( [ 1.0, 2.0, 3.0 ] );
	for ( i = 0; i < 3; i++ ) {
		residual = 0.0;
		for ( j = 0; j < 3; j++ ) {
			residual += Acopy[ i + ( j * 3 ) ] * X[ j ];
		}
		residual -= Borig[ i ];
		assert.ok( Math.abs( residual ) < 1e-12, 'residual[' + i + '] = ' + residual );
	}
});

test( 'dgesvx: FACT=F, EQUED=B, ROWCND and COLCND from the supplied R and C (TRANS=N and T)', function t() {
	const cases = [ [ 'no-transpose', fact_f_equed_b_trans_n ], [ 'transpose', fact_f_equed_b_trans_t ] ];
	let IWORK;
	let rcond;
	let equed;
	let IPIV;
	let FERR;
	let BERR;
	let WORK;
	let info;
	let AF;
	let tc;
	let r;
	let c;
	let B;
	let X;
	let k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ][ 1 ];
		AF = new Float64Array( 9 );
		IPIV = new Int32Array( 3 );
		r = new Float64Array( 3 );
		c = new Float64Array( 3 );
		X = new Float64Array( 3 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		WORK = new Float64Array( 12 );
		IWORK = new Int32Array( 3 );
		rcond = new Float64Array( 1 );
		equed = [ 'none' ];
		dgesvx( 'not-factored', 'no-transpose', 3, 1, testA(), 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, new Float64Array( [ 6.0, 5.0, 4.0 ] ), 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

		// Smallest and largest scale factors are not the first ones:
		r = new Float64Array( [ 0.5, 4.0, 2.0 ] );
		c = new Float64Array( [ 3.0, 0.25, 1.0 ] );
		B = new Float64Array( [ 1.0, 2.0, 3.0 ] );
		equed = [ 'both' ];
		info = dgesvx( 'factored', cases[ k ][ 0 ], 3, 1, testA(), 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
		assert.equal( info, tc.info );
		assert.equal( equed[ 0 ], 'both' );
		assertArrayClose( X, tc.x, 1e-12, 'x' );
		assertArrayClose( FERR, tc.ferr, 1e-12, 'ferr' );
		assertArrayClose( BERR, tc.berr, 1e-12, 'berr' );
		assertClose( rcond[ 0 ], tc.rcond, 1e-12, 'rcond' );
		assertClose( WORK[ 0 ], tc.rpvgrw, 1e-12, 'rpvgrw' );
	}
});

test( 'dgesvx: FACT=F with a scale factor that is not positive returns INFO = -11 (R) or -12 (C) and touches nothing', function t() {
	const EQUED = {
		'R': 'row',
		'C': 'column',
		'B': 'both'
	};
	const cases = [ bad_scale_row_zero, bad_scale_row_negative, bad_scale_col_zero, bad_scale_col_negative, bad_scale_both ];
	let IWORK;
	let rcond;
	let equed;
	let IPIV;
	let FERR;
	let BERR;
	let WORK;
	let info;
	let AF;
	let tc;
	let r;
	let c;
	let B;
	let X;
	let k;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		AF = new Float64Array( 9 );
		IPIV = new Int32Array( 3 );
		X = new Float64Array( 3 );
		FERR = new Float64Array( 1 );
		BERR = new Float64Array( 1 );
		WORK = new Float64Array( 12 );
		IWORK = new Int32Array( 3 );
		rcond = new Float64Array( 1 );
		equed = [ 'none' ];
		dgesvx( 'not-factored', 'no-transpose', 3, 1, testA(), 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, new Float64Array( 3 ), 1, 0, new Float64Array( 3 ), 1, 0, new Float64Array( [ 6.0, 5.0, 4.0 ] ), 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );

		r = new Float64Array( tc.r );
		c = new Float64Array( tc.c );
		B = new Float64Array( [ 1.0, 2.0, 3.0 ] );
		X = new Float64Array( [ -7.0, -7.0, -7.0 ] );
		FERR = new Float64Array( [ -7.0 ] );
		BERR = new Float64Array( [ -7.0 ] );
		rcond = new Float64Array( [ -7.0 ] );
		equed = [ EQUED[ tc.equed ] ];
		info = dgesvx( 'factored', 'no-transpose', 3, 1, testA(), 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, 3, 0, X, 1, 3, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
		assert.equal( info, tc.info, tc.name + ': info' );
		assert.equal( equed[ 0 ], EQUED[ tc.equed ], tc.name + ': equed' );
		assert.deepEqual( Array.from( X ), tc.x, tc.name + ': x' );
		assert.deepEqual( Array.from( B ), tc.b, tc.name + ': b' );
		assert.deepEqual( Array.from( FERR ), tc.ferr, tc.name + ': ferr' );
		assert.deepEqual( Array.from( BERR ), tc.berr, tc.name + ': berr' );
		assert.equal( rcond[ 0 ], tc.rcond, tc.name + ': rcond' );
		assert.deepEqual( Array.from( r ), tc.r, tc.name + ': r' );
		assert.deepEqual( Array.from( c ), tc.c, tc.name + ': c' );
	}
});

test( 'dgesvx: NRHS=0 still factors A and computes RCOND and the reciprocal pivot growth factor', function t() {
	const IWORK = new Int32Array( 3 );
	const rcond = new Float64Array( [ -7.0 ] );
	const equed = [ 'none' ];
	const WORK = new Float64Array( 12 );
	const IPIV = new Int32Array( 3 );
	const tc = nrhs_zero;
	const AF = new Float64Array( 9 ).fill( -7.0 );
	const A = new Float64Array( [ 2.0, 4.0, 1.0, 1.0, 3.0, 5.0, 3.0, 1.0, 2.0 ] );
	let info;
	WORK[ 0 ] = -7.0;
	info = dgesvx( 'not-factored', 'no-transpose', 3, 0, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, new Float64Array( 3 ), 1, 0, new Float64Array( 3 ), 1, 0, new Float64Array( 3 ), 1, 3, 0, new Float64Array( 3 ), 1, 3, 0, rcond, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], 'none' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-14, 'rcond' );
	assertArrayClose( AF, tc.af, 1e-14, 'af' );
	assert.deepEqual( Array.from( IPIV ), tc.ipiv.map( function sub1( v ) {
		return v - 1;
	}) );
	assertClose( WORK[ 0 ], tc.rpvgrw, 1e-14, 'rpvgrw' );
});

test( 'dgesvx: NRHS=0 with FACT=E equilibrates, factors A and computes RCOND', function t() {
	const IWORK = new Int32Array( 3 );
	const rcond = new Float64Array( [ -7.0 ] );
	const equed = [ 'none' ];
	const WORK = new Float64Array( 12 );
	const IPIV = new Int32Array( 3 );
	const tc = nrhs_zero_equil;
	const AF = new Float64Array( 9 ).fill( -7.0 );
	const A = new Float64Array( [ 1.0e6, 1.0, 1.0, 1.0, 1.0e-3, 1.0, 1.0, 1.0, 1.0e3 ] );
	const r = new Float64Array( 3 );
	const c = new Float64Array( 3 );
	let info;
	WORK[ 0 ] = -7.0;
	info = dgesvx( 'equilibrate', 'no-transpose', 3, 0, A, 1, 3, 0, AF, 1, 3, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, new Float64Array( 3 ), 1, 3, 0, new Float64Array( 3 ), 1, 3, 0, rcond, new Float64Array( 1 ), 1, 0, new Float64Array( 1 ), 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], 'both' );
	assertClose( rcond[ 0 ], tc.rcond, 1e-12, 'rcond' );
	assertArrayClose( A, tc.a, 1e-14, 'a' );
	assertArrayClose( AF, tc.af, 1e-14, 'af' );
	assertArrayClose( r, tc.r, 1e-14, 'r' );
	assertArrayClose( c, tc.c, 1e-14, 'c' );
	assert.deepEqual( Array.from( IPIV ), tc.ipiv.map( function sub1( v ) {
		return v - 1;
	}) );
	assertClose( WORK[ 0 ], tc.rpvgrw, 1e-14, 'rpvgrw' );
});

test( 'dgesvx: N=0 sets RCOND = 1, FERR = BERR = 0 for every right-hand side, and WORK[0] = 1', function t() {
	const IWORK = new Int32Array( 1 );
	const rcond = new Float64Array( [ -7.0 ] );
	const equed = [ 'none' ];
	const WORK = new Float64Array( [ -7.0 ] );
	const FERR = new Float64Array( [ -7.0, -7.0 ] );
	const BERR = new Float64Array( [ -7.0, -7.0 ] );
	const tc = n_zero_nrhs2;
	let info;
	info = dgesvx( 'not-factored', 'no-transpose', 0, 2, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 1, 0, new Int32Array( 0 ), 1, 0, equed, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 0, new Float64Array( 0 ), 1, 1, 0, new Float64Array( 0 ), 1, 1, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
	assert.equal( info, tc.info );
	assert.equal( rcond[ 0 ], tc.rcond );
	assert.deepEqual( Array.from( FERR ), tc.ferr );
	assert.deepEqual( Array.from( BERR ), tc.berr );
	assert.equal( WORK[ 0 ], tc.rpvgrw );
});
