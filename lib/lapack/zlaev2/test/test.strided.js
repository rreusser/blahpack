/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zlaev2 from './../lib/strided.js';


// FIXTURES //

import realDiagonal from './fixtures/real_diagonal.json' with { type: 'json' };
import realOffdiag from './fixtures/real_offdiag.json' with { type: 'json' };
import imagB from './fixtures/imag_b.json' with { type: 'json' };
import complexB from './fixtures/complex_b.json' with { type: 'json' };
import identity from './fixtures/identity.json' with { type: 'json' };
import negativeDiag from './fixtures/negative_diag.json' with { type: 'json' };
import smZero from './fixtures/sm_zero.json' with { type: 'json' };
import equalDiag from './fixtures/equal_diag.json' with { type: 'json' };
import largeValues from './fixtures/large_values.json' with { type: 'json' };
import dfNegative from './fixtures/df_negative.json' with { type: 'json' };
import signedZeroB from './fixtures/signed_zero_b.json' with { type: 'json' };
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import { assertReference, toHex } from '../../../../test/harness/exact.js';

const fixtures = {
	'real_diagonal': realDiagonal,
	'real_offdiag': realOffdiag,
	'imag_b': imagB,
	'complex_b': complexB,
	'identity': identity,
	'negative_diag': negativeDiag,
	'sm_zero': smZero,
	'equal_diag': equalDiag,
	'large_values': largeValues,
	'df_negative': dfNegative
};


// FUNCTIONS //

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
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Checks all five outputs of zlaev2 against fixture values.
*
* @private
* @param {Object} out - result from zlaev2
* @param {Object} tc - test case from fixture
* @param {number} tol - tolerance
*/
function checkResult( out, tc, tol ) {
	assertClose( out.rt1, tc.rt1, tol, 'rt1' );
	assertClose( out.rt2, tc.rt2, tol, 'rt2' );
	assertClose( out.cs1, tc.cs1, tol, 'cs1' );
	assertClose( out.sn1r, tc.sn1r, tol, 'sn1r' );
	assertClose( out.sn1i, tc.sn1i, tol, 'sn1i' );
}


// TESTS //

test( 'zlaev2 is a function', function t() {
	assert.strictEqual( typeof zlaev2, 'function' );
} );

test( 'zlaev2: real diagonal (b=0, a > c)', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = realDiagonal;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: real off-diagonal (b is real)', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = realOffdiag;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: pure imaginary b', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = imagB;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: complex b (general case)', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = complexB;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: identity matrix (a=c=1, b=0)', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = identity;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: negative diagonal with complex b', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = negativeDiag;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: sm = 0 path (a = -c)', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = smZero;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: equal diagonal with complex b', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = equalDiag;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: large values', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = largeValues;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: df < 0 path (a < c)', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );

	const tc = dfNegative;
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 );
	const out = {
		'rt1': rt1[ 0 ],
		'rt2': rt2[ 0 ],
		'cs1': cs1[ 0 ],
		'sn1r': sn1v[ 0 ],
		'sn1i': sn1v[ 1 ]
	}; // eslint-disable-line max-len
	checkResult( out, tc, 1e-14 );
} );

test( 'zlaev2: rt1 has larger absolute value than rt2', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	let tc, i;

	const names = [ 'real_diagonal', 'real_offdiag', 'imag_b', 'complex_b', 'identity', 'negative_diag', 'sm_zero', 'equal_diag', 'large_values', 'df_negative' ]; // eslint-disable-line max-len
	for ( i = 0; i < names.length; i += 1 ) {
		tc = fixtures[ names[ i ] ];
		zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 ); // eslint-disable-line max-len
		assert.ok( Math.abs( rt1[ 0 ] ) >= Math.abs( rt2[ 0 ] ), names[ i ] + ': |rt1| >= |rt2|' ); // eslint-disable-line max-len
	}
} );

test( 'zlaev2: eigenvector is unit length (cs1^2 + |sn1|^2 = 1)', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	let norm, tc, i;

	const names = [ 'real_diagonal', 'real_offdiag', 'imag_b', 'complex_b', 'identity', 'negative_diag', 'sm_zero', 'equal_diag', 'large_values', 'df_negative' ]; // eslint-disable-line max-len
	for ( i = 0; i < names.length; i += 1 ) {
		tc = fixtures[ names[ i ] ];
		zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 ); // eslint-disable-line max-len
		norm = Math.sqrt( ( cs1[ 0 ] * cs1[ 0 ] ) + ( sn1v[ 0 ] * sn1v[ 0 ] ) + ( sn1v[ 1 ] * sn1v[ 1 ] ) ); // eslint-disable-line max-len
		assertClose( norm, 1.0, 1e-14, names[ i ] + ': eigenvector should be unit length' ); // eslint-disable-line max-len
	}
} );

test( 'zlaev2: verifies Hermitian diagonalization property', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	let t11r, t11i, t12r, t12i, t21r, t21i, t22r, t22i, d11r, d12r, d21r, d22r;
	let csnr, csni, tc, i;

	const names = [ 'real_diagonal', 'real_offdiag', 'imag_b', 'complex_b', 'identity', 'negative_diag', 'sm_zero', 'equal_diag', 'large_values', 'df_negative' ]; // eslint-disable-line max-len
	for ( i = 0; i < names.length; i += 1 ) {
		tc = fixtures[ names[ i ] ];
		zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 ); // eslint-disable-line max-len

		// Q^H * H * Q = D where Q = [cs1, -conj(sn1); sn1, cs1]

		// H = [[a, b], [conj(b), c]], a and c real

		// conj(sn1) = (sn1r, -sn1i)
		csnr = sn1v[ 0 ];
		csni = -sn1v[ 1 ];

		// T = H * Q: column 1 = H * [cs1; sn1], column 2 = H * [-conj(sn1); cs1]

		// t11 = a*cs1 + b*sn1
		t11r = ( tc.ar * cs1[ 0 ] ) + ( tc.br * sn1v[ 0 ] ) - ( tc.bi * sn1v[ 1 ] ); // eslint-disable-line max-len
		t11i = ( tc.br * sn1v[ 1 ] ) + ( tc.bi * sn1v[ 0 ] );

		// t21 = conj(b)*cs1 + c*sn1
		t21r = ( tc.br * cs1[ 0 ] ) + ( tc.cr * sn1v[ 0 ] );
		t21i = ( -tc.bi * cs1[ 0 ] ) + ( tc.cr * sn1v[ 1 ] );

		// t12 = a*(-conj(sn1)) + b*cs1
		t12r = ( -tc.ar * csnr ) + ( tc.br * cs1[ 0 ] );
		t12i = ( -tc.ar * csni ) + ( tc.bi * cs1[ 0 ] );

		// t22 = conj(b)*(-conj(sn1)) + c*cs1
		t22r = ( -tc.br * csnr ) - ( tc.bi * csni ) + ( tc.cr * cs1[ 0 ] ); // eslint-disable-line max-len
		t22i = ( -tc.br * csni ) + ( tc.bi * csnr );

		// D = Q^H * T: Q^H = [cs1, conj(sn1); -sn1, cs1]

		// d11 = cs1*t11 + conj(sn1)*t21
		d11r = ( cs1[ 0 ] * t11r ) + ( csnr * t21r ) - ( csni * t21i );

		// d22 = -sn1*t12 + cs1*t22
		d22r = ( -sn1v[ 0 ] * t12r ) + ( sn1v[ 1 ] * t12i ) + ( cs1[ 0 ] * t22r ); // eslint-disable-line max-len

		// d12 = cs1*t12 + conj(sn1)*t22
		d12r = ( cs1[ 0 ] * t12r ) + ( csnr * t22r ) - ( csni * t22i );

		// d21 = -sn1*t11 + cs1*t21
		d21r = ( -sn1v[ 0 ] * t11r ) + ( sn1v[ 1 ] * t11i ) + ( cs1[ 0 ] * t21r ); // eslint-disable-line max-len

		assertClose( d11r, rt1[ 0 ], 1e-10, names[ i ] + ': diag(1,1)=rt1' );
		assertClose( d22r, rt2[ 0 ], 1e-10, names[ i ] + ': diag(2,2)=rt2' );
		assertClose( d12r, 0.0, 1e-6, names[ i ] + ': off(1,2)=0' );
		assertClose( d21r, 0.0, 1e-6, names[ i ] + ': off(2,1)=0' );
	}
} );

test( 'zlaev2: eigenvalues scale and the eigenvector is invariant when [a b; conj(b) c] is scaled by 2^-600 and 2^600 (ticket 0142)', function t() {
	const scales = [ Math.pow( 2, -600 ), Math.pow( 2, 600 ) ];
	const rt10 = new Float64Array( 1 );
	const rt20 = new Float64Array( 1 );
	const cs10 = new Float64Array( 1 );
	const sn10 = new Complex128Array( 1 );
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn10v = reinterpret( sn10, 0 );
	const sn1v = reinterpret( sn1, 0 );
	let s;
	let k;

	zlaev2( new Complex128( 1.5, 0.0 ), new Complex128( 0.7, -1.3 ), new Complex128( -0.4, 0.0 ), rt10, rt20, cs10, sn10, 0 ); // eslint-disable-line max-len
	for ( k = 0; k < scales.length; k++ ) {
		s = scales[ k ];
		zlaev2( new Complex128( 1.5 * s, 0.0 ), new Complex128( 0.7 * s, -1.3 * s ), new Complex128( -0.4 * s, 0.0 ), rt1, rt2, cs1, sn1, 0 ); // eslint-disable-line max-len
		assert.strictEqual( rt1[ 0 ], rt10[ 0 ] * s, 'rt1 (s=' + s + ')' );
		assert.strictEqual( rt2[ 0 ], rt20[ 0 ] * s, 'rt2 (s=' + s + ')' );
		assert.strictEqual( cs1[ 0 ], cs10[ 0 ], 'cs1 (s=' + s + ')' );
		assert.strictEqual( sn1v[ 0 ], sn10v[ 0 ], 'sn1 re (s=' + s + ')' );
		assert.strictEqual( sn1v[ 1 ], sn10v[ 1 ], 'sn1 im (s=' + s + ')' );
	}
});

test( 'zlaev2: W = conj(B)/|B| divides by ( |B|, +0 ), as the reference does (B = (-0, -1))', function t() {
	const rt1 = new Float64Array( 1 );
	const rt2 = new Float64Array( 1 );
	const cs1 = new Float64Array( 1 );
	const sn1 = new Complex128Array( 1 );
	const sn1v = reinterpret( sn1, 0 );
	const tc = signedZeroB;

	// JSON keeps the sign of `-0`, so `tc.br` is -0:
	assert.ok( Object.is( tc.br, -0.0 ), 'fixture br is -0' );
	zlaev2( new Complex128( tc.ar, tc.ai ), new Complex128( tc.br, tc.bi ), new Complex128( tc.cr, tc.ci ), rt1, rt2, cs1, sn1, 0 ); // eslint-disable-line max-len

	// Rt1, rt2 and cs1 are real and follow the reference's operation order: bit-exact.
	assert.strictEqual( rt1[ 0 ], tc.rt1, 'rt1' );
	assert.strictEqual( rt2[ 0 ], tc.rt2, 'rt2' );
	assert.strictEqual( cs1[ 0 ], tc.cs1, 'cs1' );
	// SN1's real part is +0 in the reference (gfortran's mixed division and product), -0 componentwise:
	assertReference( [ sn1v[ 0 ], sn1v[ 1 ] ], [ toHex( tc.sn1r ), toHex( tc.sn1i ) ], 'sn1' );
});
