// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import ztrsyl from './../lib/strided.js';
import battery from './fixtures/battery.json' with { type: 'json' };

// FIXTURES //

import nn_basic_2x2 from './fixtures/nn_basic_2x2.json' with { type: 'json' };
import nn_isgn__1 from './fixtures/nn_isgn_-1.json' with { type: 'json' };
import cn_basic from './fixtures/cn_basic.json' with { type: 'json' };
import nc_basic from './fixtures/nc_basic.json' with { type: 'json' };
import cc_basic from './fixtures/cc_basic.json' with { type: 'json' };
import m_0 from './fixtures/m_0.json' with { type: 'json' };
import n_0 from './fixtures/n_0.json' with { type: 'json' };
import m_1_n_1 from './fixtures/m_1_n_1.json' with { type: 'json' };
import nn_3x3 from './fixtures/nn_3x3.json' with { type: 'json' };
import cn_3x3 from './fixtures/cn_3x3.json' with { type: 'json' };
import cc_isgn__1_3x3 from './fixtures/cc_isgn_-1_3x3.json' with { type: 'json' };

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
* Build the standard 2x2 test matrices A, B, C for the complex Sylvester tests.
* Returns { A, B, C } as Complex128Arrays with Float64Array views.
* Uses LDA=MAXN=3 in Fortran, but JS uses compact N=2 (stride = 1, N).
*/
function build2x2() {
	const N = 2;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	// A(0,0) = (1, 0.5)
	Av[ (0 + 0*N)*2 ] = 1.0; Av[ (0 + 0*N)*2 + 1 ] = 0.5;
	// A(0,1) = (0.3, 0.1)
	Av[ (0 + 1*N)*2 ] = 0.3; Av[ (0 + 1*N)*2 + 1 ] = 0.1;
	// A(1,1) = (3, -0.5)
	Av[ (1 + 1*N)*2 ] = 3.0; Av[ (1 + 1*N)*2 + 1 ] = -0.5;

	const B = new Complex128Array( N * N );
	const Bv = reinterpret( B, 0 );
	// B(0,0) = (2, 0.3)
	Bv[ (0 + 0*N)*2 ] = 2.0; Bv[ (0 + 0*N)*2 + 1 ] = 0.3;
	// B(0,1) = (0.4, -0.2)
	Bv[ (0 + 1*N)*2 ] = 0.4; Bv[ (0 + 1*N)*2 + 1 ] = -0.2;
	// B(1,1) = (4, 0.7)
	Bv[ (1 + 1*N)*2 ] = 4.0; Bv[ (1 + 1*N)*2 + 1 ] = 0.7;

	const C = new Complex128Array( N * N );
	const Cv = reinterpret( C, 0 );
	// C(0,0) = (5, 1)
	Cv[ (0 + 0*N)*2 ] = 5.0; Cv[ (0 + 0*N)*2 + 1 ] = 1.0;
	// C(0,1) = (6, -1)
	Cv[ (0 + 1*N)*2 ] = 6.0; Cv[ (0 + 1*N)*2 + 1 ] = -1.0;
	// C(1,0) = (7, 2)
	Cv[ (1 + 0*N)*2 ] = 7.0; Cv[ (1 + 0*N)*2 + 1 ] = 2.0;
	// C(1,1) = (8, -2)
	Cv[ (1 + 1*N)*2 ] = 8.0; Cv[ (1 + 1*N)*2 + 1 ] = -2.0;

	return { A: A, B: B, C: C, Cv: Cv, N: N };
}

/**
* Build the 3x3 test matrices for larger tests.
*/
function build3x3() {
	const N = 3;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	Av[ (0 + 0*N)*2 ] = 1.0; Av[ (0 + 0*N)*2 + 1 ] = 0.5;
	Av[ (0 + 1*N)*2 ] = 0.3; Av[ (0 + 1*N)*2 + 1 ] = 0.1;
	Av[ (0 + 2*N)*2 ] = 0.1; Av[ (0 + 2*N)*2 + 1 ] = -0.05;
	Av[ (1 + 1*N)*2 ] = 2.0; Av[ (1 + 1*N)*2 + 1 ] = -0.3;
	Av[ (1 + 2*N)*2 ] = 0.2; Av[ (1 + 2*N)*2 + 1 ] = 0.15;
	Av[ (2 + 2*N)*2 ] = 3.0; Av[ (2 + 2*N)*2 + 1 ] = 0.8;

	const B = new Complex128Array( N * N );
	const Bv = reinterpret( B, 0 );
	Bv[ (0 + 0*N)*2 ] = 4.0; Bv[ (0 + 0*N)*2 + 1 ] = -0.2;
	Bv[ (0 + 1*N)*2 ] = 0.5; Bv[ (0 + 1*N)*2 + 1 ] = 0.3;
	Bv[ (0 + 2*N)*2 ] = 0.2; Bv[ (0 + 2*N)*2 + 1 ] = -0.1;
	Bv[ (1 + 1*N)*2 ] = 5.0; Bv[ (1 + 1*N)*2 + 1 ] = 0.4;
	Bv[ (1 + 2*N)*2 ] = 0.3; Bv[ (1 + 2*N)*2 + 1 ] = 0.2;
	Bv[ (2 + 2*N)*2 ] = 6.0; Bv[ (2 + 2*N)*2 + 1 ] = -0.6;

	const C = new Complex128Array( N * N );
	const Cv = reinterpret( C, 0 );
	Cv[ (0 + 0*N)*2 ] = 1.0; Cv[ (0 + 0*N)*2 + 1 ] = 2.0;
	Cv[ (0 + 1*N)*2 ] = 3.0; Cv[ (0 + 1*N)*2 + 1 ] = -1.0;
	Cv[ (0 + 2*N)*2 ] = 5.0; Cv[ (0 + 2*N)*2 + 1 ] = 0.5;
	Cv[ (1 + 0*N)*2 ] = 2.0; Cv[ (1 + 0*N)*2 + 1 ] = 4.0;
	Cv[ (1 + 1*N)*2 ] = 4.0; Cv[ (1 + 1*N)*2 + 1 ] = -2.0;
	Cv[ (1 + 2*N)*2 ] = 6.0; Cv[ (1 + 2*N)*2 + 1 ] = 1.0;
	Cv[ (2 + 0*N)*2 ] = 3.0; Cv[ (2 + 0*N)*2 + 1 ] = 6.0;
	Cv[ (2 + 1*N)*2 ] = 5.0; Cv[ (2 + 1*N)*2 + 1 ] = -3.0;
	Cv[ (2 + 2*N)*2 ] = 7.0; Cv[ (2 + 2*N)*2 + 1 ] = 1.5;

	return { A: A, B: B, C: C, Cv: Cv, N: N };
}

// TESTS //

test( 'ztrsyl: NN basic 2x2', function t() {
	const tc = nn_basic_2x2;
	const m = build2x2();
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'no-transpose', 'no-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( Array.from( m.Cv ), tc.C, 1e-12, 'C' );
});

test( 'ztrsyl: NN isgn=-1', function t() {
	const tc = nn_isgn__1;
	const m = build2x2();
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'no-transpose', 'no-transpose', -1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( Array.from( m.Cv ), tc.C, 1e-12, 'C' );
});

test( 'ztrsyl: CN basic (conjugate transpose A)', function t() {
	const tc = cn_basic;
	const m = build2x2();
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'conjugate-transpose', 'no-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( Array.from( m.Cv ), tc.C, 1e-12, 'C' );
});

test( 'ztrsyl: NC basic (conjugate transpose B)', function t() {
	const tc = nc_basic;
	const m = build2x2();
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'no-transpose', 'conjugate-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( Array.from( m.Cv ), tc.C, 1e-12, 'C' );
});

test( 'ztrsyl: CC basic (conjugate transpose both)', function t() {
	const tc = cc_basic;
	const m = build2x2();
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'conjugate-transpose', 'conjugate-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( Array.from( m.Cv ), tc.C, 1e-12, 'C' );
});

test( 'ztrsyl: M=0 quick return', function t() {
	const tc = m_0;
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array( 4 );
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'no-transpose', 'no-transpose', 1, 0, 2, A, 1, 2, 0, B, 1, 2, 0, C, 1, 2, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
});

test( 'ztrsyl: N=0 quick return', function t() {
	const tc = n_0;
	const A = new Complex128Array( 4 );
	const B = new Complex128Array( 4 );
	const C = new Complex128Array( 4 );
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'no-transpose', 'no-transpose', 1, 2, 0, A, 1, 2, 0, B, 1, 2, 0, C, 1, 2, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
});

test( 'ztrsyl: M=1 N=1', function t() {
	const tc = m_1_n_1;
	const A = new Complex128Array( 1 );
	const B = new Complex128Array( 1 );
	const C = new Complex128Array( 1 );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Cv = reinterpret( C, 0 );
	Av[ 0 ] = 2.0; Av[ 1 ] = 1.0;
	Bv[ 0 ] = 3.0; Bv[ 1 ] = -1.0;
	Cv[ 0 ] = 10.0; Cv[ 1 ] = 5.0;
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'no-transpose', 'no-transpose', 1, 1, 1, A, 1, 1, 0, B, 1, 1, 0, C, 1, 1, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( Array.from( Cv ), tc.C, 1e-12, 'C' );
});

test( 'ztrsyl: NN 3x3', function t() {
	const tc = nn_3x3;
	const m = build3x3();
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'no-transpose', 'no-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( Array.from( m.Cv ), tc.C, 1e-12, 'C' );
});

test( 'ztrsyl: CN 3x3', function t() {
	const tc = cn_3x3;
	const m = build3x3();
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'conjugate-transpose', 'no-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( Array.from( m.Cv ), tc.C, 1e-12, 'C' );
});

test( 'ztrsyl: CC isgn=-1 3x3', function t() {
	const tc = cc_isgn__1_3x3;
	const m = build3x3();
	const scale = new Float64Array( 1 );

	const info = ztrsyl( 'conjugate-transpose', 'conjugate-transpose', -1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );

	assert.strictEqual( info, tc.info, 'info' );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( Array.from( m.Cv ), tc.C, 1e-12, 'C' );
});

/**
* Build 2x2 matrices where A(k,k) + sgn*B(l,l) is near zero to trigger
* the da11 <= smin perturbation branch and info=1 return.
* A(0,0) = (eps, 0), B(0,0) = (-eps, 0) with isgn=+1 => a11 ~ 0
*/
function buildNearSingular() {
	const N = 2;
	const eps = 1e-320;
	const A = new Complex128Array( N * N );
	const Av = reinterpret( A, 0 );
	Av[ (0 + 0*N)*2 ] = eps; Av[ (0 + 0*N)*2 + 1 ] = 0.0;
	Av[ (0 + 1*N)*2 ] = 0.1; Av[ (0 + 1*N)*2 + 1 ] = 0.05;
	Av[ (1 + 1*N)*2 ] = 2.0; Av[ (1 + 1*N)*2 + 1 ] = 0.0;

	const B = new Complex128Array( N * N );
	const Bv = reinterpret( B, 0 );
	Bv[ (0 + 0*N)*2 ] = -eps; Bv[ (0 + 0*N)*2 + 1 ] = 0.0;
	Bv[ (0 + 1*N)*2 ] = 0.2; Bv[ (0 + 1*N)*2 + 1 ] = -0.1;
	Bv[ (1 + 1*N)*2 ] = 3.0; Bv[ (1 + 1*N)*2 + 1 ] = 0.0;

	const C = new Complex128Array( N * N );
	const Cv = reinterpret( C, 0 );
	Cv[ (0 + 0*N)*2 ] = 1.0; Cv[ (0 + 0*N)*2 + 1 ] = 0.5;
	Cv[ (0 + 1*N)*2 ] = 2.0; Cv[ (0 + 1*N)*2 + 1 ] = -0.3;
	Cv[ (1 + 0*N)*2 ] = 3.0; Cv[ (1 + 0*N)*2 + 1 ] = 1.0;
	Cv[ (1 + 1*N)*2 ] = 4.0; Cv[ (1 + 1*N)*2 + 1 ] = -1.0;

	return { A: A, B: B, C: C, Cv: Cv, N: N };
}

test( 'ztrsyl: NN near-singular - da11 perturbation', function t() {
	const m = buildNearSingular();
	const scale = new Float64Array( 1 );
	const info = ztrsyl( 'no-transpose', 'no-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );
	// info=1 indicates perturbation was needed
	assert.strictEqual( info, 1, 'info should be 1 (perturbed)' );
	assert.ok( scale[ 0 ] > 0 && scale[ 0 ] <= 1.0, 'scale should be in (0, 1]' );
});

test( 'ztrsyl: CN near-singular - da11 perturbation with conj transpose A', function t() {
	const m = buildNearSingular();
	const scale = new Float64Array( 1 );
	const info = ztrsyl( 'conjugate-transpose', 'no-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );
	assert.strictEqual( info, 1, 'info should be 1 (perturbed)' );
	assert.ok( scale[ 0 ] > 0 && scale[ 0 ] <= 1.0, 'scale should be in (0, 1]' );
});

test( 'ztrsyl: CC near-singular - da11 perturbation with conj transpose both', function t() {
	const m = buildNearSingular();
	const scale = new Float64Array( 1 );
	const info = ztrsyl( 'conjugate-transpose', 'conjugate-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );
	assert.strictEqual( info, 1, 'info should be 1 (perturbed)' );
	assert.ok( scale[ 0 ] > 0 && scale[ 0 ] <= 1.0, 'scale should be in (0, 1]' );
});

test( 'ztrsyl: NC near-singular - da11 perturbation with conj transpose B', function t() {
	const m = buildNearSingular();
	const scale = new Float64Array( 1 );
	const info = ztrsyl( 'no-transpose', 'conjugate-transpose', 1, m.N, m.N, m.A, 1, m.N, 0, m.B, 1, m.N, 0, m.C, 1, m.N, 0, scale );
	assert.strictEqual( info, 1, 'info should be 1 (perturbed)' );
	assert.ok( scale[ 0 ] > 0 && scale[ 0 ] <= 1.0, 'scale should be in (0, 1]' );
});

// Tests using 2x2 matrices with A(0,0)=B(0,0)=0 and large C to trigger scaloc
test( 'ztrsyl: NN scaloc - overflow protection scaling', function t() {
	// 2x2: A(0,0)+B(0,0)=0 => perturbed. Large C triggers scaloc.
	const A = new Complex128Array( [ 0, 0, 0, 0, 1, 0, 5, 0 ] );
	const B = new Complex128Array( [ 0, 0, 0, 0, 1, 0, 5, 0 ] );
	const C = new Complex128Array( [ 2e276, 2e276, 1, 0, 0, 0, 1, 0 ] );
	const scale = new Float64Array( 1 );
	const info = ztrsyl( 'no-transpose', 'no-transpose', 1, 2, 2, A, 1, 2, 0, B, 1, 2, 0, C, 1, 2, 0, scale );
	assert.strictEqual( info, 1, 'info should be 1 (perturbed)' );
});

test( 'ztrsyl: CN scaloc - overflow protection with conj transpose A', function t() {
	const A = new Complex128Array( [ 0, 0, 0, 0, 1, 0, 5, 0 ] );
	const B = new Complex128Array( [ 0, 0, 0, 0, 1, 0, 5, 0 ] );
	const C = new Complex128Array( [ 2e276, 2e276, 1, 0, 0, 0, 1, 0 ] );
	const scale = new Float64Array( 1 );
	const info = ztrsyl( 'conjugate-transpose', 'no-transpose', 1, 2, 2, A, 1, 2, 0, B, 1, 2, 0, C, 1, 2, 0, scale );
	assert.strictEqual( info, 1, 'info should be 1 (perturbed)' );
});

test( 'ztrsyl: CC scaloc - overflow protection with conj transpose both', function t() {
	const A = new Complex128Array( [ 0, 0, 0, 0, 1, 0, 5, 0 ] );
	const B = new Complex128Array( [ 0, 0, 0, 0, 1, 0, 5, 0 ] );
	const C = new Complex128Array( [ 2e276, 2e276, 1, 0, 0, 0, 1, 0 ] );
	const scale = new Float64Array( 1 );
	const info = ztrsyl( 'conjugate-transpose', 'conjugate-transpose', 1, 2, 2, A, 1, 2, 0, B, 1, 2, 0, C, 1, 2, 0, scale );
	assert.strictEqual( info, 1, 'info should be 1 (perturbed)' );
});

test( 'ztrsyl: NC scaloc - overflow protection with conj transpose B', function t() {
	const A = new Complex128Array( [ 0, 0, 0, 0, 1, 0, 5, 0 ] );
	const B = new Complex128Array( [ 0, 0, 0, 0, 1, 0, 5, 0 ] );
	const C = new Complex128Array( [ 2e276, 2e276, 1, 0, 0, 0, 1, 0 ] );
	const scale = new Float64Array( 1 );
	const info = ztrsyl( 'no-transpose', 'conjugate-transpose', 1, 2, 2, A, 1, 2, 0, B, 1, 2, 0, C, 1, 2, 0, scale );
	assert.strictEqual( info, 1, 'info should be 1 (perturbed)' );
});


// REFERENCE BATTERY (ticket 0110) //

// `fixtures/battery.json` holds, for every TRANA x TRANB x ISGN, upper
// triangular A and B (M, N in 1..6, entries with a random phase) from eight
// families (well conditioned; B's diagonal made from A's so that A11 vanishes
// exactly or to 1e-14 and the SMIN perturbation sets INFO = 1; a right-hand
// side near 1e298 over small diagonals, so every solve rescales; entries near
// 1e-298, so SMIN = SMLNUM; log-uniform magnitudes; large off-diagonals; a
// log-uniform right-hand side over the whole range; a right-hand side near
// 1e300..1e307), plus M = N = 1 cases at each threshold of the solve (SMIN,
// DA11 < 1, DB > BIGNUM*DA11), and the reference outputs C, SCALE and INFO
// (`test/fortran/test_ztrsyl.f90`), which the JS matches bit for bit. Each
// case runs three times: column-major with padding rows (A and B NaN, C a
// sentinel) and a sentinel tail past C; then a strided, offset layout and a
// row-major one, whose results must agree with the first bit for bit. A write
// outside C (a scaling loop one column long) changes a sentinel; a read outside
// A or B reads NaN.
//
// Seven cases (`MODULUS_CASES`) differ from the reference in C (INFO and SCALE
// agree): each has INFO = 1, with SMIN = EPS * max|a_ij| from zlange, whose
// complex modulus (`cmplx.absAt`, mx*sqrt(1 + (mn/mx)^2)) differs in the last
// bit from gfortran's ABS (libm hypot), which `hypot` in lib/util.js matches (ticket 0146)
// With zlange's modulus computed by that `hypot`, all
// 145 cases match the reference bit for bit. The perturbed solve divides by
// SMIN, so the one-ulp difference becomes a few ulps of C, which those cases
// check normwise; in `battery_27_f2r1_CN-1` an exactly singular pivot amplifies
// it to 8% of the norm, so only INFO, SCALE and the layout invariance are
// checked there.
const MODULUS_CASES = {
	'battery_19_f2r1_NN-1': 2e-15,
	'battery_27_f2r1_CN-1': -1,
	'battery_65_f5r1_NN1': 2e-15,
	'battery_66_f5r2_NN1': 2e-15,
	'battery_72_f5r2_NC-1': 2e-15,
	'battery_75_f5r1_CN-1': 2e-15,
	'battery_80_f5r2_CC-1': 2e-15
};

/**
* Copies a packed column-major complex matrix (interleaved) into a strided buffer whose other slots hold `fill`.
*
* @private
* @param {Array} v - packed column-major entries, interleaved
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - columns
* @param {Object} s - layout in complex elements (`s1`, `s2`, `o`)
* @param {number} fill - value of the other slots
* @returns {Complex128Array} buffer
*/
function place( v, M, N, s, fill ) {
	const out = new Complex128Array( s.o + ( s.s1 * M ) + ( s.s2 * N ) + 3 );
	const ov = reinterpret( out, 0 );
	let i;
	let j;
	ov.fill( fill );
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			ov[ 2 * ( s.o + ( i * s.s1 ) + ( j * s.s2 ) ) ] = num( v[ 2 * ( i + ( j * M ) ) ] );
			ov[ ( 2 * ( s.o + ( i * s.s1 ) + ( j * s.s2 ) ) ) + 1 ] = num( v[ ( 2 * ( i + ( j * M ) ) ) + 1 ] );
		}
	}
	return out;
}

/**
* Returns the packed column-major entries (interleaved) of a strided complex matrix, and asserts that every other slot still holds the sentinel.
*
* @private
* @param {Complex128Array} buf - buffer
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - columns
* @param {Object} s - layout in complex elements (`s1`, `s2`, `o`)
* @param {number} fill - sentinel
* @param {string} msg - message
* @returns {Array} entries
*/
function gatherMatrix( buf, M, N, s, fill, msg ) {
	const bv = reinterpret( buf, 0 );
	const inside = new Uint8Array( buf.length );
	const out = [];
	let idx;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		for ( i = 0; i < M; i++ ) {
			idx = s.o + ( i * s.s1 ) + ( j * s.s2 );
			inside[ idx ] = 1;
			out.push( bv[ 2 * idx ], bv[ ( 2 * idx ) + 1 ] );
		}
	}
	for ( i = 0; i < buf.length; i++ ) {
		if ( !inside[ i ] ) {
			assert.ok( Object.is( bv[ 2 * i ], fill ) && Object.is( bv[ ( 2 * i ) + 1 ], fill ), msg + ': slot ' + i + ' outside the matrix was written (' + bv[ 2 * i ] + ', ' + bv[ ( 2 * i ) + 1 ] + ')' );
		}
	}
	return out;
}

/**
* Returns a layout (in complex elements) for an M-by-N matrix.
*
* @private
* @param {string} kind - `'col'` (padded column-major), `'strided'` (strided, offset) or `'row'` (row-major)
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - columns
* @returns {Object} layout
*/
function layoutOf( kind, M, N ) {
	if ( kind === 'col' ) {
		return {
			's1': 1,
			's2': M + 2,
			'o': 0
		};
	}
	if ( kind === 'strided' ) {
		return {
			's1': 2,
			's2': ( 2 * M ) + 3,
			'o': 3
		};
	}
	return {
		's1': N + 1,
		's2': 1,
		'o': 1
	};
}

/**
* Decodes a fixture value (`"NaN"` for a NaN).
*
* @private
* @param {*} v - value
* @returns {number} number
*/
function num( v ) {
	return ( v === 'NaN' ) ? NaN : v;
}

/**
* Solves one battery case in a given layout.
*
* @private
* @param {Object} tc - test case
* @param {string} kind - layout kind
* @param {number} fill - sentinel of C's other slots
* @returns {Object} results
*/
function solveBattery( tc, kind, fill ) {
	const la = layoutOf( kind, tc.M, tc.M );
	const lb = layoutOf( kind, tc.N, tc.N );
	const lc = layoutOf( kind, tc.M, tc.N );
	const A = place( tc.A, tc.M, tc.M, la, NaN );
	const B = place( tc.B, tc.N, tc.N, lb, NaN );
	const C = place( tc.C0, tc.M, tc.N, lc, fill );
	const scale = new Float64Array([ -1.0 ]);
	const info = ztrsyl( ( tc.trana === 'N' ) ? 'no-transpose' : 'conjugate-transpose', ( tc.tranb === 'N' ) ? 'no-transpose' : 'conjugate-transpose', tc.isgn, tc.M, tc.N, A, la.s1, la.s2, la.o, B, lb.s1, lb.s2, lb.o, C, lc.s1, lc.s2, lc.o, scale ); // eslint-disable-line max-len
	return {
		'info': info,
		'scale': scale[ 0 ],
		'C': gatherMatrix( C, tc.M, tc.N, lc, fill, tc.name + ' (' + kind + '): C' )
	};
}

/**
* Asserts that two arrays agree to a tolerance relative to the largest entry of the expected array (no check if the tolerance is negative).
*
* @private
* @param {Array} actual - actual entries
* @param {Array} expected - expected entries
* @param {number} tol - normwise relative tolerance
* @param {string} msg - message
*/
function assertNormwise( actual, expected, tol, msg ) {
	let nrm = 0.0;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length' );
	if ( tol < 0.0 ) {
		return;
	}
	for ( i = 0; i < expected.length; i++ ) {
		nrm = Math.max( nrm, Math.abs( expected[ i ] ) );
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) <= tol * nrm, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] );
	}
}

test( 'ztrsyl.strided: reference battery (C, scale, info; poisoned storage; sentinels; layout invariance)', function t() {
	const counts = {
		'info': 0,
		'scaled': 0
	};
	let other;
	let base;
	let tc;
	let k;
	for ( k = 0; k < battery.length; k++ ) {
		tc = battery[ k ];
		base = solveBattery( tc, 'col', 4096.0 );
		assert.equal( base.info, tc.info, tc.name + ': info' );
		assert.ok( Object.is( base.scale, tc.scale ), tc.name + ': scale expected ' + tc.scale + ', got ' + base.scale );
		if ( Object.hasOwn( MODULUS_CASES, tc.name ) ) {
			assertNormwise( base.C, tc.C.map( num ), MODULUS_CASES[ tc.name ], tc.name + ': C (ticket 0146)' );
		} else {
			assert.deepStrictEqual( base.C, tc.C.map( num ), tc.name + ': C' );
		}
		other = solveBattery( tc, 'strided', 1.0e300 );
		assert.ok( Object.is( other.scale, base.scale ), tc.name + ': strided scale' );
		assert.equal( other.info, base.info, tc.name + ': strided info' );
		assert.deepStrictEqual( other.C, base.C, tc.name + ': strided C' );
		other = solveBattery( tc, 'row', 1.0e300 );
		assert.ok( Object.is( other.scale, base.scale ), tc.name + ': row-major scale' );
		assert.equal( other.info, base.info, tc.name + ': row-major info' );
		assert.deepStrictEqual( other.C, base.C, tc.name + ': row-major C' );
		counts.info += base.info;
		counts.scaled += ( base.scale < 1.0 ) ? 1 : 0;
	}
	assert.ok( counts.info > 0 && counts.scaled > 0, 'the battery reaches the perturbation (' + counts.info + ') and the scaling (' + counts.scaled + ')' );
});
