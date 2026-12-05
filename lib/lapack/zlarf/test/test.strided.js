import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarf from './../lib/strided.js';


// FIXTURES //

import zlarfLeft3x2 from './fixtures/zlarf_left_3x2.json' with { type: 'json' };
import zlarfRight2x3 from './fixtures/zlarf_right_2x3.json' with { type: 'json' };
import zlarfTauZero from './fixtures/zlarf_tau_zero.json' with { type: 'json' };
import zlarfNZero from './fixtures/zlarf_n_zero.json' with { type: 'json' };
import zlarfLeft4x3 from './fixtures/zlarf_left_4x3.json' with { type: 'json' };


// FUNCTIONS //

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

test( 'zlarf: left side, 3x2 matrix', function t() {
	const tc = zlarfLeft3x2;
	// v = [1+0i, 0.5+0.5i, -0.3+0.2i]
	const v = new Complex128Array( [ 1.0, 0.0, 0.5, 0.5, -0.3, 0.2 ] );
	const tau = new Complex128Array( [ 1.5, 0.3 ] );
	// C is 3x2 col-major: col1=[1+0i,3+1i,5+2i], col2=[2+1i,4-1i,6+0i]
	const C = new Complex128Array( [
		1.0, 0.0,  3.0, 1.0,  5.0, 2.0,   // col 1
		2.0, 1.0,  4.0, -1.0, 6.0, 0.0    // col 2
	]);
	const work = new Complex128Array( 20 );

	// strideC1=1 (row stride in complex elems), strideC2=3 (col stride = LDA=3)
	zlarf( 'left', 3, 2, v, 1, 0, tau, 0, C, 1, 3, 0, work, 1, 0 );
	assertArrayClose( Array.from( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zlarf: right side, 2x3 matrix', function t() {
	const tc = zlarfRight2x3;
	const v = new Complex128Array( [ 1.0, 0.0, 0.5, 0.5, -0.3, 0.2 ] );
	const tau = new Complex128Array( [ 1.5, 0.3 ] );
	// C is 2x3 col-major
	const C = new Complex128Array( [
		1.0, 0.0,  2.0, 1.0,   // col 1
		3.0, 1.0,  4.0, -1.0,  // col 2
		5.0, 2.0,  6.0, 0.0    // col 3
	]);
	const work = new Complex128Array( 20 );

	zlarf( 'right', 2, 3, v, 1, 0, tau, 0, C, 1, 2, 0, work, 1, 0 );
	assertArrayClose( Array.from( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zlarf: tau=0 (identity)', function t() {
	const tc = zlarfTauZero;
	const v = new Complex128Array( [ 1.0, 0.0, 0.5, 0.5 ] );
	const tau = new Complex128Array( [ 0.0, 0.0 ] );
	const C = new Complex128Array( [
		1.0, 0.0,  2.0, 1.0,
		3.0, 2.0,  4.0, 3.0
	]);
	const work = new Complex128Array( 20 );

	zlarf( 'left', 2, 2, v, 1, 0, tau, 0, C, 1, 2, 0, work, 1, 0 );
	assertArrayClose( Array.from( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zlarf: n=0', function t() {
	const tc = zlarfNZero;
	const v = new Complex128Array( [ 1.0, 0.0 ] );
	const tau = new Complex128Array( [ 1.0, 0.0 ] );
	const C = new Complex128Array( [ 1.0, 0.0 ] );
	const work = new Complex128Array( 20 );

	zlarf( 'left', 1, 0, v, 1, 0, tau, 0, C, 1, 1, 0, work, 1, 0 );
	assertArrayClose( Array.from( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zlarf: v with trailing zeros (lastv reduced)', function t() {
	// v = [1+0i, 0.5+0.5i, 0+0i] — trailing zero should cause lastv=2
	// Only first 2 rows of C should be modified; row 2 stays unchanged.
	const v = new Complex128Array( [ 1.0, 0.0, 0.5, 0.5, 0.0, 0.0 ] );
	const tau = new Complex128Array( [ 1.5, 0.3 ] );
	const C = new Complex128Array( [
		1.0, 0.0,  3.0, 1.0,  5.0, 2.0,
		2.0, 1.0,  4.0, -1.0, 6.0, 0.0
	]);
	let Cv = reinterpret( C, 0 );
	const origRow2re0 = Cv[ 4 ]; // row2, col0
	const origRow2im0 = Cv[ 5 ];
	const origRow2re1 = Cv[ 10 ]; // row2, col1
	const origRow2im1 = Cv[ 11 ];
	const work = new Complex128Array( 20 );

	zlarf( 'left', 3, 2, v, 1, 0, tau, 0, C, 1, 3, 0, work, 1, 0 );
	// Row 2 should be unchanged because v[2]=0
	Cv = reinterpret( C, 0 );
	assert.strictEqual( Cv[ 4 ], origRow2re0 );
	assert.strictEqual( Cv[ 5 ], origRow2im0 );
	assert.strictEqual( Cv[ 10 ], origRow2re1 );
	assert.strictEqual( Cv[ 11 ], origRow2im1 );
});

test( 'zlarf: negative strideV', function t() {
	// Same logical v=[1+0i, 0.5+0.5i] stored reversed with strideV=-1
	// Physical: [-0.3, 0.2, 0.5, 0.5, 1.0, 0.0], offsetV=2, strideV=-1
	// maps to: v[0]=phys[2]=(1,0), v[1]=phys[1]=(0.5,0.5), v[2]=phys[0]=(-0.3,0.2)
	//
	// Use same C as the positive-stride left_3x2 test for comparison.
	const vfwd = new Complex128Array( [ 1.0, 0.0, 0.5, 0.5, -0.3, 0.2 ] );
	const tau = new Complex128Array( [ 1.5, 0.3 ] );
	const C1 = new Complex128Array( [
		1.0, 0.0,  3.0, 1.0,  5.0, 2.0,
		2.0, 1.0,  4.0, -1.0, 6.0, 0.0
	]);
	const C2 = new Complex128Array( [
		1.0, 0.0,  3.0, 1.0,  5.0, 2.0,
		2.0, 1.0,  4.0, -1.0, 6.0, 0.0
	]);
	const work1 = new Complex128Array( 20 );
	const work2 = new Complex128Array( 20 );

	// Forward stride
	zlarf( 'left', 3, 2, vfwd, 1, 0, tau, 0, C1, 1, 3, 0, work1, 1, 0 );

	// Reversed: store v in reverse order, use strideV=-1, offsetV=2
	const vrev = new Complex128Array( [ -0.3, 0.2, 0.5, 0.5, 1.0, 0.0 ] );
	zlarf( 'left', 3, 2, vrev, -1, 2, tau, 0, C2, 1, 3, 0, work2, 1, 0 );

	// Should produce same result
	const C1v = reinterpret( C1, 0 );
	const C2v = reinterpret( C2, 0 );
	for ( let i = 0; i < C1v.length; i++ ) {
		assert.strictEqual( C2v[ i ], C1v[ i ], 'C[' + i + ']' );
	}
});

test( 'zlarf: left side, 4x3 matrix', function t() {
	const tc = zlarfLeft4x3;
	const v = new Complex128Array( [
		1.0, 0.0,  0.2, 0.3,  -0.5, 0.1,  0.4, -0.6
	]);
	const tau = new Complex128Array( [ 1.2, -0.4 ] );
	const C = new Complex128Array( [
		1.0, 0.0,   0.0, 1.0,   2.0, -1.0,  3.0, 0.5,
		-1.0, 2.0,  0.5, 0.5,   1.5, -0.5, -2.0, 1.0,
		0.0, 0.0,   1.0, 1.0,  -0.5, 0.0,   2.0, -2.0
	]);
	const work = new Complex128Array( 20 );

	zlarf( 'left', 4, 3, v, 1, 0, tau, 0, C, 1, 4, 0, work, 1, 0 );
	assertArrayClose( Array.from( reinterpret( C, 0 ) ), tc.C, 'C' );
});

test( 'zlarf: negative strideV with v(1) = 0 matches the positive stride', function t() {
	// Logical v = [ 0, 0.5+0.5i, -0.3+0.2i ]: the lastv scan must start at
	// logical element lastv, not at offsetV, whatever the sign of strideV
	const C0 = [ 1.0, 0.0, 3.0, 1.0, 5.0, 2.0, 2.0, 1.0, 4.0, -1.0, 6.0, 0.0 ];
	const C1 = new Complex128Array( C0 );
	const C2 = new Complex128Array( C0 );
	const tau = new Complex128Array( [ 1.5, 0.3 ] );
	zlarf( 'left', 3, 2, new Complex128Array( [ 0.0, 0.0, 0.5, 0.5, -0.3, 0.2 ] ), 1, 0, tau, 0, C1, 1, 3, 0, new Complex128Array( 4 ), 1, 0 ); // eslint-disable-line max-len
	zlarf( 'left', 3, 2, new Complex128Array( [ -0.3, 0.2, 0.5, 0.5, 0.0, 0.0 ] ), -1, 2, tau, 0, C2, 1, 3, 0, new Complex128Array( 4 ), 1, 0 ); // eslint-disable-line max-len
	assertArrayClose( Array.from( reinterpret( C2, 0 ) ), Array.from( reinterpret( C1, 0 ) ), 'C' ); // eslint-disable-line max-len
	assert.notDeepStrictEqual( Array.from( reinterpret( C1, 0 ) ), C0, 'C changed' );
});

test( 'zlarf: rows of C facing trailing zeros of v are never read, and nothing past v is read', function t() {
	// v = [ 1, i, 0 ] and tau = 1 give H = I - v*v^H, which maps rows 1 and 2 of C to i*C(2,:) and -i*C(1,:) exactly and leaves row 3 alone. Row 3 of C is NaN (a trimmed row is never read) and v is followed by a zero (the scan starts at v(3), not past it):
	const v = new Complex128Array( [ 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0 ] );
	const tau = new Complex128Array( [ 1.0, 0.0 ] );
	const C = new Complex128Array( [
		1.0, 2.0, 3.0, -1.0, NaN, NaN,
		-2.0, 0.5, 4.0, 1.5, NaN, NaN
	]);
	const Cv = reinterpret( C, 0 );
	zlarf( 'left', 3, 2, v, 1, 0, tau, 0, C, 1, 3, 0, new Complex128Array( 2 ), 1, 0 );
	assert.deepStrictEqual( Array.from( Cv.slice( 0, 4 ) ), [ 1.0, 3.0, 2.0, -1.0 ], 'column 1' );
	assert.deepStrictEqual( Array.from( Cv.slice( 6, 10 ) ), [ -1.5, 4.0, 0.5, 2.0 ], 'column 2' );
	assert.ok( Number.isNaN( Cv[ 4 ] ) && Number.isNaN( Cv[ 5 ] ) && Number.isNaN( Cv[ 10 ] ) && Number.isNaN( Cv[ 11 ] ), 'row 3 untouched' );
});
