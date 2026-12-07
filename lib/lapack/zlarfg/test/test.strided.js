import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarfg from './../lib/strided.js';
import wrapper from './../lib/zlarfg.js';

// Fixtures
import zlarfgBasicReal from './fixtures/zlarfg_basic_real.json' with { type: 'json' };
import zlarfgComplex from './fixtures/zlarfg_complex.json' with { type: 'json' };
import zlarfgNOne from './fixtures/zlarfg_n_one.json' with { type: 'json' };
import zlarfgXZeroAlphaComplex from './fixtures/zlarfg_x_zero_alpha_complex.json' with { type: 'json' };
import zlarfgStride2 from './fixtures/zlarfg_stride2.json' with { type: 'json' };
import zlarfgLarger from './fixtures/zlarfg_larger.json' with { type: 'json' };
import zlarfgRescaling from './fixtures/zlarfg_rescaling.json' with { type: 'json' };
import zlarfgZladiv from './fixtures/zlarfg_zladiv.json' with { type: 'json' };
import zlarfgXPastEnd from './fixtures/zlarfg_x_past_end.json' with { type: 'json' };
import zlarfgAlphrNegZero from './fixtures/zlarfg_alphr_neg_zero.json' with { type: 'json' };
import zlarfgAlphrNegZeroComplex from './fixtures/zlarfg_alphr_neg_zero_complex.json' with { type: 'json' };
import zlarfgAlphrNegZeroRescaled from './fixtures/zlarfg_alphr_neg_zero_rescaled.json' with { type: 'json' };

function assertClose( actual, expected, msg ) {
	const relErr = Math.abs( actual - expected ) / Math.max( Math.abs( expected ), 1e-30 );
	assert.ok( relErr <= 1e-12, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' );
}

function assertArrayClose( actual, expected, label ) {
	let i;
	assert.strictEqual( actual.length, expected.length, label + ' length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], label + '[' + i + ']' );
	}
}

test( 'zlarfg: basic real case', function t() {
	const tc = zlarfgBasicReal;
	const alpha = new Complex128Array( [ 3.0, 0.0 ] );
	const x = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( Array.from( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( Array.from( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfg: complex case', function t() {
	const tc = zlarfgComplex;
	const alpha = new Complex128Array( [ 2.0, 1.0 ] );
	const x = new Complex128Array( [ 1.0, -1.0, 0.5, 0.5 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( Array.from( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( Array.from( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfg: n=1 (no x vector)', function t() {
	const tc = zlarfgNOne;
	const alpha = new Complex128Array( [ 5.0, 3.0 ] );
	const x = new Complex128Array( 0 );
	const tau = new Complex128Array( 1 );

	zlarfg( 1, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( Array.from( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( Array.from( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
});

test( 'zlarfg: n=0 (quick return)', function t() {
	const alpha = new Complex128Array( [ 5.0, 3.0 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 0, alpha, 0, new Complex128Array( 0 ), 1, 0, tau, 0 );
	const tauv = reinterpret( tau, 0 );
	assert.strictEqual( tauv[ 0 ], 0.0 );
	assert.strictEqual( tauv[ 1 ], 0.0 );
});

test( 'zlarfg: x=0, alpha real => tau=0', function t() {
	const alpha = new Complex128Array( [ 4.0, 0.0 ] );
	const x = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	const tauv = reinterpret( tau, 0 );
	assert.strictEqual( tauv[ 0 ], 0.0 );
	assert.strictEqual( tauv[ 1 ], 0.0 );
});

test( 'zlarfg: x=0, alpha complex => non-trivial', function t() {
	const tc = zlarfgXZeroAlphaComplex;
	const alpha = new Complex128Array( [ 4.0, 3.0 ] );
	const x = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( Array.from( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( Array.from( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
});

test( 'zlarfg: stride=2', function t() {
	const tc = zlarfgStride2;
	const alpha = new Complex128Array( [ 2.0, -1.0 ] );
	const x = new Complex128Array( [ 1.0, 2.0, 99.0, 99.0, 3.0, 4.0, 99.0, 99.0 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 3, alpha, 0, x, 2, 0, tau, 0 );
	assertArrayClose( Array.from( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( Array.from( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfg: larger case n=5', function t() {
	const tc = zlarfgLarger;
	const alpha = new Complex128Array( [ 1.0, 1.0 ] );
	const x = new Complex128Array( [ 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 5, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( Array.from( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( Array.from( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfg: very small values trigger rescaling loop', function t() {
	const tc = zlarfgRescaling;
	const alpha = new Complex128Array( [ 1e-310, 0.0 ] );
	const x = new Complex128Array( [ 1e-310, 0.0, 1e-310, 0.0 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertArrayClose( Array.from( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assertArrayClose( Array.from( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assertArrayClose( Array.from( reinterpret( x, 0 ) ), tc.x, 'x' );
});

/**
* Asserts the defining property of a complex elementary reflector: with `v = [1; x]` and `H = I - tau*v*v^H`, `H^H * u = [beta; 0]`, and `|beta| = norm(u)`.
*
* @private
* @param {Array} u - original `[alpha; x]` as interleaved real/imaginary parts
* @param {Array} v - reflector vector `[1; x]` as interleaved real/imaginary parts
* @param {Array} tauv - `tau` as `[re, im]`
* @param {number} beta - returned (real) `beta`
* @param {number} tol - absolute tolerance relative to `norm(u)`
*/
function assertReflector( u, v, tauv, beta, tol ) {
	let nrm;
	let sr;
	let si;
	let tr;
	let ti;
	let wr;
	let wi;
	let i;

	// s = v^H * u
	sr = 0.0;
	si = 0.0;
	nrm = 0.0;
	for ( i = 0; i < u.length; i += 2 ) {
		sr += ( v[ i ] * u[ i ] ) + ( v[ i + 1 ] * u[ i + 1 ] );
		si += ( v[ i ] * u[ i + 1 ] ) - ( v[ i + 1 ] * u[ i ] );
		nrm += ( u[ i ] * u[ i ] ) + ( u[ i + 1 ] * u[ i + 1 ] );
	}
	nrm = Math.sqrt( nrm );

	// t = conj(tau) * s
	tr = ( tauv[ 0 ] * sr ) + ( tauv[ 1 ] * si );
	ti = ( tauv[ 0 ] * si ) - ( tauv[ 1 ] * sr );
	for ( i = 0; i < u.length; i += 2 ) {
		wr = u[ i ] - ( ( v[ i ] * tr ) - ( v[ i + 1 ] * ti ) );
		wi = u[ i + 1 ] - ( ( v[ i ] * ti ) + ( v[ i + 1 ] * tr ) );
		assert.ok( Math.abs( wr - ( ( i === 0 ) ? beta : 0.0 ) ) <= tol * nrm, 'H^H*u re[' + ( i / 2 ) + ']: ' + wr ); // eslint-disable-line max-len
		assert.ok( Math.abs( wi ) <= tol * nrm, 'H^H*u im[' + ( i / 2 ) + ']: ' + wi ); // eslint-disable-line max-len
	}
	assert.ok( Math.abs( Math.abs( beta ) - nrm ) <= tol * nrm, '|beta| = norm(u)' ); // eslint-disable-line max-len
}

test( 'zlarfg: zero real part of alpha (sign of zero alpha)', function t() {
	const alpha = new Complex128Array( [ 0.0, 1.0 ] );
	const x = new Complex128Array( [ 1.0, 0.0, 2.0, 1.0 ] );
	const tau = new Complex128Array( 1 );
	let av;
	let xv;
	let tv;

	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	av = Array.from( reinterpret( alpha, 0 ) );
	xv = Array.from( reinterpret( x, 0 ) );
	tv = Array.from( reinterpret( tau, 0 ) );

	// Reference ZLARFG (LAPACK 3.12.0, gfortran) output; SIGN(.,+0) is positive, so beta < 0:
	assertArrayClose( av, [ -2.64575131106459072, 0.0 ], 'alpha' );
	assertArrayClose( tv, [ 1.0, 3.77964473009227198e-1 ], 'tau' );
	assertArrayClose( xv, [ 3.30718913883073784e-1, -1.24999999999999972e-1, 7.86437827766147568e-1, 8.07189138830738395e-2 ], 'x' ); // eslint-disable-line max-len
	assertReflector( [ 0.0, 1.0, 1.0, 0.0, 2.0, 1.0 ], [ 1.0, 0.0 ].concat( xv ), tv, av[ 0 ], 1e-14 ); // eslint-disable-line max-len
});

test( 'zlarfg: tiny input with zero real part of alpha (scaling loop)', function t() {
	const SCALE = 1e300;
	const alpha = new Complex128Array( [ 0.0, 1e-300 ] );
	const x = new Complex128Array( [ 1e-300, 0.0, 2e-300, 1e-300 ] );
	const tau = new Complex128Array( 1 );
	const sAlpha = new Complex128Array( [ 0.0, 1.0 ] );
	const sx = new Complex128Array( [ 1.0, 0.0, 2.0, 1.0 ] );
	const sTau = new Complex128Array( 1 );
	let av;
	let xv;
	let tv;

	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	av = Array.from( reinterpret( alpha, 0 ) );
	xv = Array.from( reinterpret( x, 0 ) );
	tv = Array.from( reinterpret( tau, 0 ) );

	// Reference ZLARFG (LAPACK 3.12.0, gfortran) output:
	assertArrayClose( [ av[ 0 ] * SCALE, av[ 1 ] ], [ -2.64575131106459103, 0.0 ], 'alpha' ); // eslint-disable-line max-len
	assertArrayClose( tv, [ 1.0, 3.77964473009227198e-1 ], 'tau' );
	assertArrayClose( xv, [ 3.30718913883073784e-1, -1.24999999999999972e-1, 7.86437827766147568e-1, 8.07189138830738395e-2 ], 'x' ); // eslint-disable-line max-len

	// Same computation on inputs scaled into normal range:
	zlarfg( 3, sAlpha, 0, sx, 1, 0, sTau, 0 );
	assertArrayClose( [ av[ 0 ] * SCALE, av[ 1 ] ], Array.from( reinterpret( sAlpha, 0 ) ), 'alpha vs scaled' ); // eslint-disable-line max-len
	assertArrayClose( tv, Array.from( reinterpret( sTau, 0 ) ), 'tau vs scaled' );
	assertArrayClose( xv, Array.from( reinterpret( sx, 0 ) ), 'x vs scaled' );

	// H^H * u = [beta; 0] (u scaled by 1e300; H is scale-invariant):
	assertReflector( [ 0.0, 1.0, 1.0, 0.0, 2.0, 1.0 ], [ 1.0, 0.0 ].concat( xv ), tv, av[ 0 ] * SCALE, 1e-14 ); // eslint-disable-line max-len
});

test( 'zlarfg: N = 0 sets tau to 0, as the reference does (both interfaces)', function t() {
	// ZLARFG sets TAU = ZERO for N <= 0; strided.js used to return before
	// base.js, leaving a stale tau (ticket 0094 PR).
	const alpha = new Complex128Array( [ 3.0, 1.0 ] );
	const x = new Complex128Array( 0 );
	let tau = new Complex128Array( [ 7.0, -2.0 ] );
	zlarfg( 0, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( tau, 0 ) ), [ 0.0, 0.0 ], 'strided' );
	assert.deepStrictEqual( Array.from( reinterpret( alpha, 0 ) ), [ 3.0, 1.0 ], 'alpha unchanged' );
	tau = new Complex128Array( [ 7.0, -2.0 ] );
	wrapper( 0, alpha, x, 1, tau );
	assert.deepStrictEqual( Array.from( reinterpret( tau, 0 ) ), [ 0.0, 0.0 ], 'wrapper' );
});

test( 'zlarfg: ALPHA = ZLADIV( ONE, ALPHA-BETA ) uses ZLADIV, not Smith\'s division (bit for bit)', function t() {
	// For this input ZLADIV and gfortran's `/` differ in the last bit of x(1):
	const tc = zlarfgZladiv;
	const alpha = new Complex128Array( [ -1.0, 1.2 ] );
	const x = new Complex128Array( [ -1.44, 1.39 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 2, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assert.deepStrictEqual( Array.from( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assert.deepStrictEqual( Array.from( reinterpret( x, 0 ) ), tc.x, 'x' );
});

test( 'zlarfg: scales only the N-1 elements of x, leaving the element past its end as it was (bit for bit)', function t() {
	const tc = zlarfgXPastEnd;
	const alpha = new Complex128Array( [ 2.0, 1.0 ] );
	const x = new Complex128Array( [ 1.0, -1.0, 0.5, 0.5, 99.0, -99.0 ] );
	const tau = new Complex128Array( 1 );

	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( alpha, 0 ) ), tc.alpha, 'alpha' );
	assert.deepStrictEqual( Array.from( reinterpret( tau, 0 ) ), tc.tau, 'tau' );
	assert.deepStrictEqual( Array.from( reinterpret( x, 0 ) ), tc.x, 'x' );
});


// FUNCTIONS (BIT PATTERNS) //

/**
* Returns the double whose IEEE 754 bit pattern is the given hex string.
*
* @private
* @param {string} hex - 16 hex digits
* @returns {number} value
*/
function fromHex( hex ) {
	const v = new DataView( new ArrayBuffer( 8 ) );
	v.setBigUint64( 0, BigInt( '0x' + hex ) );
	return v.getFloat64( 0 );
}

/**
* Asserts that every value matches a fixture's hex bit patterns bit for bit (so signed zeros count).
*
* @private
* @param {Array} actual - actual values
* @param {Array<string>} bits - expected bit patterns
* @param {Array<string>} labels - value names
* @param {string} name - case name
*/
function assertBits( actual, bits, labels, name ) {
	let i;
	assert.strictEqual( actual.length, bits.length, name + ': length' );
	for ( i = 0; i < bits.length; i++ ) {
		assert.ok( Object.is( actual[ i ], fromHex( bits[ i ] ) ), name + ': ' + labels[ i ] + ': expected ' + fromHex( bits[ i ] ) + ' (' + bits[ i ] + '), got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}


// TESTS (SIGNED ZEROS) //

test( 'zlarfg: real(alpha) = -0 follows its sign bit, as gfortran SIGN does (bit for bit)', function t() {
	// BETA = -SIGN( DLAPY3( ALPHR, ALPHI, XNORM ), ALPHR ) is positive for ALPHR = -0 (ticket 0153):
	const alpha = new Complex128Array( [ -0.0, 0.0 ] );
	const x = new Complex128Array( [ 3.0, 0.0, 4.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertBits( Array.from( reinterpret( alpha, 0 ) ).concat( Array.from( reinterpret( tau, 0 ) ), Array.from( reinterpret( x, 0 ) ) ), zlarfgAlphrNegZero.bits, [ 'alphar', 'alphai', 'taur', 'taui', 'x1r', 'x1i', 'x2r', 'x2i' ], 'zlarfg_alphr_neg_zero' ); // eslint-disable-line max-len
});

test( 'zlarfg: real(alpha) = -0 with imag(alpha) nonzero follows its sign bit (bit for bit)', function t() {
	const alpha = new Complex128Array( [ -0.0, 1.0 ] );
	const x = new Complex128Array( [ 3.0, 0.0, 4.0, 0.0 ] );
	const tau = new Complex128Array( 1 );
	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertBits( Array.from( reinterpret( alpha, 0 ) ).concat( Array.from( reinterpret( tau, 0 ) ), Array.from( reinterpret( x, 0 ) ) ), zlarfgAlphrNegZeroComplex.bits, [ 'alphar', 'alphai', 'taur', 'taui', 'x1r', 'x1i', 'x2r', 'x2i' ], 'zlarfg_alphr_neg_zero_complex' ); // eslint-disable-line max-len
});

test( 'zlarfg: real(alpha) = -0 with subnormal x recomputes beta after rescaling with its sign bit (bit for bit)', function t() {
	const alpha = new Complex128Array( [ -0.0, 0.0 ] );
	const x = new Complex128Array( [ 1.0e-310, 0.0, 3.0e-310, 0.0 ] );
	const tau = new Complex128Array( 1 );
	zlarfg( 3, alpha, 0, x, 1, 0, tau, 0 );
	assertBits( Array.from( reinterpret( alpha, 0 ) ).concat( Array.from( reinterpret( tau, 0 ) ), Array.from( reinterpret( x, 0 ) ) ), zlarfgAlphrNegZeroRescaled.bits, [ 'alphar', 'alphai', 'taur', 'taui', 'x1r', 'x1i', 'x2r', 'x2i' ], 'zlarfg_alphr_neg_zero_rescaled' ); // eslint-disable-line max-len
});
