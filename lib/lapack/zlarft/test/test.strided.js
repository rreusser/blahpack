import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarft from './../lib/strided.js';

// Fixtures
import zlarftFwdCol from './fixtures/zlarft_fwd_col.json' with { type: 'json' };
import zlarftFwdCol5x3 from './fixtures/zlarft_fwd_col_5x3.json' with { type: 'json' };
import zlarftTauZero from './fixtures/zlarft_tau_zero.json' with { type: 'json' };
import zlarftBwdCol from './fixtures/zlarft_bwd_col.json' with { type: 'json' };
import zlarftFwdRow from './fixtures/zlarft_fwd_row.json' with { type: 'json' };
import zlarftBwdRow from './fixtures/zlarft_bwd_row.json' with { type: 'json' };
import zlarftRecFwdCol9x5 from './fixtures/zlarft_rec_fwd_col_9x5.json' with { type: 'json' };
import zlarftRecFwdRow9x5 from './fixtures/zlarft_rec_fwd_row_9x5.json' with { type: 'json' };
import zlarftRecBwdCol9x5 from './fixtures/zlarft_rec_bwd_col_9x5.json' with { type: 'json' };
import zlarftRecBwdRow9x5 from './fixtures/zlarft_rec_bwd_row_9x5.json' with { type: 'json' };
import zlarftRecFwdCol11x8 from './fixtures/zlarft_rec_fwd_col_11x8.json' with { type: 'json' };
import zlarftRecFwdRow11x8 from './fixtures/zlarft_rec_fwd_row_11x8.json' with { type: 'json' };
import zlarftRecBwdCol11x8 from './fixtures/zlarft_rec_bwd_col_11x8.json' with { type: 'json' };
import zlarftRecBwdRow11x8 from './fixtures/zlarft_rec_bwd_row_11x8.json' with { type: 'json' };
import zlarftRecFwdCol17x13 from './fixtures/zlarft_rec_fwd_col_17x13.json' with { type: 'json' };
import zlarftRecFwdRow17x13 from './fixtures/zlarft_rec_fwd_row_17x13.json' with { type: 'json' };
import zlarftRecBwdCol17x13 from './fixtures/zlarft_rec_bwd_col_17x13.json' with { type: 'json' };
import zlarftRecBwdRow17x13 from './fixtures/zlarft_rec_bwd_row_17x13.json' with { type: 'json' };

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

test( 'zlarft: forward, columnwise, n=4, k=2', function t() {
	const tc = zlarftFwdCol;
	// V is 4x2 (LDV=4), col-major interleaved
	const V = new Complex128Array( [
		// col 1: V(0,0)=1, V(1,0)=0.3+0.2i, V(2,0)=-0.5+0.1i, V(3,0)=0.4-0.3i
		1.0, 0.0,  0.3, 0.2,  -0.5, 0.1,  0.4, -0.3,
		// col 2: V(0,1)=0, V(1,1)=1, V(2,1)=0.6-0.4i, V(3,1)=-0.2+0.5i
		0.0, 0.0,  1.0, 0.0,  0.6, -0.4,  -0.2, 0.5
	]);
	const tau = new Complex128Array( [ 1.2, -0.3,  1.5, 0.4 ] );
	// T is 3x2 in Fortran (LDT=3), but only 2x2 is used. We store 3x2 col-major interleaved.
	const T = new Complex128Array( 6 );

	// strideV1=1 (rows), strideV2=4 (cols with LDV=4)
	// strideT1=1, strideT2=3 (LDT=3)
	// strideTAU=1
	zlarft( 'forward', 'columnwise', 4, 2, V, 1, 4, 0, tau, 1, 0, T, 1, 3, 0 );

	// Compare first 12 doubles (3x2 col-major = 6 complex values)
	assertArrayClose( Array.from( reinterpret( T, 0 ) ), tc.T, 'T' );
});

test( 'zlarft: forward, columnwise, n=5, k=3', function t() {
	const tc = zlarftFwdCol5x3;
	// V is 5x3, LDV=5
	const V = new Complex128Array( [
		// col 1
		1.0, 0.0,  0.2, 0.1,  -0.3, 0.4,  0.5, -0.2,  0.1, 0.6,
		// col 2
		0.0, 0.0,  1.0, 0.0,  0.4, -0.5,  -0.1, 0.3,  0.7, 0.2,
		// col 3
		0.0, 0.0,  0.0, 0.0,  1.0, 0.0,  0.3, 0.1,  -0.2, 0.8
	]);
	const tau = new Complex128Array( [ 1.1, 0.2,  1.3, -0.1,  1.6, 0.5 ] );
	// T is 3x3, LDT=3
	const T = new Complex128Array( 9 );

	zlarft( 'forward', 'columnwise', 5, 3, V, 1, 5, 0, tau, 1, 0, T, 1, 3, 0 );
	assertArrayClose( Array.from( reinterpret( T, 0 ) ), tc.T, 'T' );
});

test( 'zlarft: tau(0)=0 (first reflector is identity)', function t() {
	const tc = zlarftTauZero;
	const V = new Complex128Array( [
		1.0, 0.0,  0.3, 0.2,  -0.5, 0.1,  0.4, -0.3,
		0.0, 0.0,  1.0, 0.0,  0.6, -0.4,  -0.2, 0.5
	]);
	const tau = new Complex128Array( [ 0.0, 0.0,  1.5, 0.4 ] );
	const T = new Complex128Array( 6 );

	zlarft( 'forward', 'columnwise', 4, 2, V, 1, 4, 0, tau, 1, 0, T, 1, 3, 0 );
	assertArrayClose( Array.from( reinterpret( T, 0 ) ), tc.T, 'T' );
});

test( 'zlarft: backward, columnwise, n=4, k=2', function t() {
	const tc = zlarftBwdCol;
	// V for backward: last K rows have unit upper triangular
	const V = new Complex128Array( [
		// col 1: V(0,0)=0.3+0.2i, V(1,0)=-0.5+0.1i, V(2,0)=1, V(3,0)=0
		0.3, 0.2,  -0.5, 0.1,  1.0, 0.0,  0.0, 0.0,
		// col 2: V(0,1)=0.6-0.4i, V(1,1)=-0.2+0.5i, V(2,1)=0.4-0.3i, V(3,1)=1
		0.6, -0.4,  -0.2, 0.5,  0.4, -0.3,  1.0, 0.0
	]);
	const tau = new Complex128Array( [ 1.2, -0.3,  1.5, 0.4 ] );
	const T = new Complex128Array( 6 );

	zlarft( 'backward', 'columnwise', 4, 2, V, 1, 4, 0, tau, 1, 0, T, 1, 3, 0 );
	assertArrayClose( Array.from( reinterpret( T, 0 ) ), tc.T, 'T' );
});

test( 'zlarft: N=0 quick return', function t() {
	const V = new Complex128Array( 8 );
	const tau = new Complex128Array( 2 );
	const T = new Complex128Array( 6 );
	let Tv = reinterpret( T, 0 );
	Tv[ 0 ] = 99.0; // sentinel value
	zlarft( 'forward', 'columnwise', 0, 2, V, 1, 4, 0, tau, 1, 0, T, 1, 3, 0 );
	// T should be unchanged
	Tv = reinterpret( T, 0 );
	assert.strictEqual( Tv[ 0 ], 99.0 );
});

test( 'zlarft: forward, rowwise, n=4, k=2', function t() {
	const tc = zlarftFwdRow;
	// V is 2x4 (LDV=2), row-major reflectors (unit upper triangular in V1)
	const V = new Complex128Array( [
		1.0, 0.0,  0.0, 0.0,
		0.3, 0.2,  1.0, 0.0,
		-0.5, 0.1,  0.6, -0.4,
		0.4, -0.3,  -0.2, 0.5
	]);
	const tau = new Complex128Array( [ 1.2, -0.3,  1.5, 0.4 ] );
	const T = new Complex128Array( 6 );

	zlarft( 'forward', 'rowwise', 4, 2, V, 1, 2, 0, tau, 1, 0, T, 1, 3, 0 );
	assertArrayClose( Array.from( reinterpret( T, 0 ) ), tc.T, 'T' );
});

test( 'zlarft: backward, rowwise, n=4, k=2', function t() {
	const tc = zlarftBwdRow;
	const V = new Complex128Array( [
		0.3, 0.2,  0.6, -0.4,
		-0.5, 0.1,  -0.2, 0.5,
		1.0, 0.0,  0.4, -0.3,
		0.0, 0.0,  1.0, 0.0
	]);
	const tau = new Complex128Array( [ 1.2, -0.3,  1.5, 0.4 ] );
	const T = new Complex128Array( 6 );

	zlarft( 'backward', 'rowwise', 4, 2, V, 1, 2, 0, tau, 1, 0, T, 1, 3, 0 );
	assertArrayClose( Array.from( reinterpret( T, 0 ) ), tc.T, 'T' );
});

test( 'zlarft: backward, tau(1)=0 (second reflector is identity)', function t() {
	// Same V as backward test, but tau(1)=0
	// Expected: T(:,1) column should be all zeros, T(0,0) = tau(0)
	const V = new Complex128Array( [
		0.3, 0.2,  -0.5, 0.1,  1.0, 0.0,  0.0, 0.0,
		0.6, -0.4,  -0.2, 0.5,  0.4, -0.3,  1.0, 0.0
	]);
	const tau = new Complex128Array( [ 1.2, -0.3,  0.0, 0.0 ] );
	const T = new Complex128Array( 6 );

	zlarft( 'backward', 'columnwise', 4, 2, V, 1, 4, 0, tau, 1, 0, T, 1, 3, 0 );

	const Tv = reinterpret( T, 0 );
	// T(1,1) column should be zero (tau=0 path)
	assert.strictEqual( Tv[ 8 ], 0.0, 'T(1,1) re' );  // T[1*st1 + 1*st2] = T[1*2 + 1*6] = T[8]
	assert.strictEqual( Tv[ 9 ], 0.0, 'T(1,1) im' );
	// T(0,0) should be tau(0)
	assert.strictEqual( Tv[ 0 ], 1.2, 'T(0,0) re' );
	assert.strictEqual( Tv[ 1 ], -0.3, 'T(0,0) im' );
});

test( 'zlarft: backward, K=3 with leading zeros in V', function t() {
	const V = new Complex128Array( [
		0.2, 0.1,  0.4, -0.2,  -0.3, 0.5,  1.0, 0.0,  0.0, 0.0,  0.0, 0.0,
		0.0, 0.0,  0.5, 0.3,  -0.1, 0.4,  0.3, -0.1,  1.0, 0.0,  0.0, 0.0,
		0.6, -0.2,  -0.2, 0.1,  0.4, 0.3,  -0.5, 0.2,  0.1, -0.3,  1.0, 0.0
	]);
	const tau = new Complex128Array( [ 1.1, 0.2,  1.3, -0.1,  1.6, 0.5 ] );
	// T is 3x3, LDT=3
	const T = new Complex128Array( 9 );

	zlarft( 'backward', 'columnwise', 6, 3, V, 1, 6, 0, tau, 1, 0, T, 1, 3, 0 );

	const Tv = reinterpret( T, 0 );
	// Verify T is lower triangular and diagonals are tau values
	// T(0,0) = tau(0) = 1.1+0.2i
	assert.strictEqual( Tv[ 0 ], 1.1, 'T(0,0) re = tau(0) re' );
	assert.strictEqual( Tv[ 1 ], 0.2, 'T(0,0) im = tau(0) im' );
	// T(1,1) = tau(1) = 1.3-0.1i
	const idx11 = 2 + 6; // 1*st1 + 1*st2 = 1*2 + 1*6 = 8
	assert.strictEqual( Tv[ idx11 ], 1.3, 'T(1,1) re = tau(1) re' );
	assert.strictEqual( Tv[ idx11 + 1 ], -0.1, 'T(1,1) im = tau(1) im' );
	// T(2,2) = tau(2) = 1.6+0.5i
	const idx22 = 4 + 12; // 2*st1 + 2*st2 = 2*2 + 2*6 = 16
	assert.strictEqual( Tv[ idx22 ], 1.6, 'T(2,2) re = tau(2) re' );
	assert.strictEqual( Tv[ idx22 + 1 ], 0.5, 'T(2,2) im = tau(2) im' );
	// Upper triangle should be zero (backward → lower triangular T)
	// T(0,1) should be 0
	const idx01 = 0 + 6; // 0*st1 + 1*st2 = 6
	assert.strictEqual( Tv[ idx01 ], 0.0, 'T(0,1) re = 0' );
	assert.strictEqual( Tv[ idx01 + 1 ], 0.0, 'T(0,1) im = 0' );
});

test( 'zlarft: forward, rowwise, n=5, k=3 (trailing zeros in V rows)', function t() {
	// V is 3x5 with row-wise reflectors. Row 1 (second reflector) has trailing zeros.
	// This triggers lines 166-167 (lastv update for trailing zeros in rowwise).
	// Storage: strideV1=1 (rows), strideV2=3 (cols with LDV=3).
	// Data in column-major order: V(0,0), V(1,0), V(2,0), V(0,1), V(1,1), V(2,1), ...
	const V = new Complex128Array( [
		// col 0: V(0,0)=1, V(1,0)=0, V(2,0)=0
		1.0, 0.0,  0.0, 0.0,  0.0, 0.0,
		// col 1: V(0,1)=0.3+0.2i, V(1,1)=1, V(2,1)=0
		0.3, 0.2,  1.0, 0.0,  0.0, 0.0,
		// col 2: V(0,2)=-0.5+0.1i, V(1,2)=0.4-0.5i, V(2,2)=1
		-0.5, 0.1,  0.4, -0.5,  1.0, 0.0,
		// col 3: V(0,3)=0.4-0.3i, V(1,3)=0 (trailing zero!), V(2,3)=0.3+0.1i
		0.4, -0.3,  0.0, 0.0,  0.3, 0.1,
		// col 4: V(0,4)=0.1+0.6i, V(1,4)=0 (trailing zero!), V(2,4)=-0.2+0.8i
		0.1, 0.6,  0.0, 0.0,  -0.2, 0.8
	]);
	const tau = new Complex128Array( [ 1.1, 0.2,  1.3, -0.1,  1.6, 0.5 ] );
	// T is 3x3, LDT=3
	const T = new Complex128Array( 9 );

	zlarft( 'forward', 'rowwise', 5, 3, V, 1, 3, 0, tau, 1, 0, T, 1, 3, 0 );

	const Tv = reinterpret( T, 0 );
	// Verify T is upper triangular with diag = tau
	assert.strictEqual( Tv[ 0 ], 1.1, 'T(0,0) re = tau(0) re' );
	assert.strictEqual( Tv[ 1 ], 0.2, 'T(0,0) im = tau(0) im' );
	const t11 = 2 + 6;
	assert.strictEqual( Tv[ t11 ], 1.3, 'T(1,1) re = tau(1) re' );
	assert.strictEqual( Tv[ t11 + 1 ], -0.1, 'T(1,1) im = tau(1) im' );
	const t22 = 4 + 12;
	assert.strictEqual( Tv[ t22 ], 1.6, 'T(2,2) re = tau(2) re' );
	assert.strictEqual( Tv[ t22 + 1 ], 0.5, 'T(2,2) im = tau(2) im' );
	// Lower triangle should be zero (forward -> upper triangular T)
	const t10 = 2; // row 1, col 0
	assert.strictEqual( Tv[ t10 ], 0.0, 'T(1,0) re = 0' );
	assert.strictEqual( Tv[ t10 + 1 ], 0.0, 'T(1,0) im = 0' );
});

test( 'zlarft: backward, columnwise, K=3 with leading nonzero in V', function t() {
	// V is 6x3, backward columnwise. Column 1 has a leading nonzero at V(0,1)
	// to trigger the break at line 231-232 during i=1 scan.
	// For backward col-wise with K=3, N=6:
	// - i=2 (last): skips inner block
	// - i=1: scans V(:,1) for leading zeros at jj=0. V(0,1) is nonzero => break
	// - i=0: loop jj from 0 to -1, doesn't run
	const V = new Complex128Array( [
		// col 0: V(0,0)=0.1+0.2i, V(1,0)=-0.3+0.1i, V(2,0)=0.5, V(3,0)=1, V(4,0)=0, V(5,0)=0
		0.1, 0.2,  -0.3, 0.1,  0.5, 0.0,  1.0, 0.0,  0.0, 0.0,  0.0, 0.0,
		// col 1: V(0,1)=0.2+0.1i (NONZERO!), V(1,1)=0.4+0.3i, V(2,1)=-0.2+0.5i, V(3,1)=0.3, V(4,1)=1, V(5,1)=0
		0.2, 0.1,  0.4, 0.3,  -0.2, 0.5,  0.3, 0.0,  1.0, 0.0,  0.0, 0.0,
		// col 2: V(0,2)=0, V(1,2)=0, V(2,2)=0.6-0.1i, V(3,2)=-0.4, V(4,2)=0.2+0.3i, V(5,2)=1
		0.0, 0.0,  0.0, 0.0,  0.6, -0.1,  -0.4, 0.0,  0.2, 0.3,  1.0, 0.0
	]);
	const tau = new Complex128Array( [ 1.1, 0.2,  1.3, -0.1,  1.6, 0.5 ] );
	const T = new Complex128Array( 9 );

	zlarft( 'backward', 'columnwise', 6, 3, V, 1, 6, 0, tau, 1, 0, T, 1, 3, 0 );

	const Tv = reinterpret( T, 0 );
	// Verify T is lower triangular with diag = tau
	assert.strictEqual( Tv[ 0 ], 1.1, 'T(0,0) re = tau(0) re' );
	assert.strictEqual( Tv[ 1 ], 0.2, 'T(0,0) im = tau(0) im' );
	const t11 = 2 + 6;
	assert.strictEqual( Tv[ t11 ], 1.3, 'T(1,1) re = tau(1) re' );
	assert.strictEqual( Tv[ t11 + 1 ], -0.1, 'T(1,1) im = tau(1) im' );
	const t22 = 4 + 12;
	assert.strictEqual( Tv[ t22 ], 1.6, 'T(2,2) re = tau(2) re' );
	assert.strictEqual( Tv[ t22 + 1 ], 0.5, 'T(2,2) im = tau(2) im' );
	// Upper triangle should be zero (backward = lower triangular T)
	const t01 = 0 + 6;
	assert.strictEqual( Tv[ t01 ], 0.0, 'T(0,1) re = 0' );
	assert.strictEqual( Tv[ t01 + 1 ], 0.0, 'T(0,1) im = 0' );
});

test( 'zlarft: backward, rowwise, n=6, k=3 (leading zeros)', function t() {
	// V is 3x6 with row-wise reflectors, backward direction.
	// K=3 so that the backward rowwise leading-zero scan (lines 263-268) is exercised.
	// Storage: strideV1=1, strideV2=3 (col-major of K=3 x N=6 matrix)
	// V(i,j) = complex index i + j*3
	// For backward rowwise, unit lower triangular is in last K columns:
	//   V(i, N-K+i) = 1, V(i, N-K+j) = 0 for j > i
	// Row 1 should have V(1,0) = 0 (leading zero) to trigger lastv = jj+1 (lines 267-268)
	//
	// Col-major order: V(0,0),V(1,0),V(2,0), V(0,1),V(1,1),V(2,1), ...
	const V = new Complex128Array( [
		// col 0: V(0,0)=0.1+0.2i, V(1,0)=0 (LEADING ZERO for row 1!), V(2,0)=0
		0.1, 0.2,  0.0, 0.0,  0.0, 0.0,
		// col 1: V(0,1)=-0.3+0.1i, V(1,1)=0.4+0.3i, V(2,1)=0
		-0.3, 0.1,  0.4, 0.3,  0.0, 0.0,
		// col 2: V(0,2)=0.5, V(1,2)=-0.2+0.5i, V(2,2)=0.6-0.1i
		0.5, 0.0,  -0.2, 0.5,  0.6, -0.1,
		// col 3 (N-K+0=3): V(0,3)=1 (unit), V(1,3)=0.3, V(2,3)=-0.4
		1.0, 0.0,  0.3, 0.0,  -0.4, 0.0,
		// col 4 (N-K+1=4): V(0,4)=0, V(1,4)=1 (unit), V(2,4)=0.2+0.3i
		0.0, 0.0,  1.0, 0.0,  0.2, 0.3,
		// col 5 (N-K+2=5): V(0,5)=0, V(1,5)=0, V(2,5)=1 (unit)
		0.0, 0.0,  0.0, 0.0,  1.0, 0.0
	]);
	const tau = new Complex128Array( [ 1.1, 0.2,  1.3, -0.1,  1.6, 0.5 ] );
	const T = new Complex128Array( 9 );

	zlarft( 'backward', 'rowwise', 6, 3, V, 1, 3, 0, tau, 1, 0, T, 1, 3, 0 );

	const Tv = reinterpret( T, 0 );
	// Verify T is lower triangular with diag = tau
	assert.strictEqual( Tv[ 0 ], 1.1, 'T(0,0) re = tau(0) re' );
	assert.strictEqual( Tv[ 1 ], 0.2, 'T(0,0) im = tau(0) im' );
	const t11 = 2 + 6;
	assert.strictEqual( Tv[ t11 ], 1.3, 'T(1,1) re = tau(1) re' );
	assert.strictEqual( Tv[ t11 + 1 ], -0.1, 'T(1,1) im = tau(1) im' );
	const t22 = 4 + 12;
	assert.strictEqual( Tv[ t22 ], 1.6, 'T(2,2) re = tau(2) re' );
	assert.strictEqual( Tv[ t22 + 1 ], 0.5, 'T(2,2) im = tau(2) im' );
	// Upper triangle should be zero (backward = lower triangular)
	const t01 = 0 + 6;
	assert.strictEqual( Tv[ t01 ], 0.0, 'T(0,1) re = 0' );
	assert.strictEqual( Tv[ t01 + 1 ], 0.0, 'T(0,1) im = 0' );
});

test( 'zlarft: backward, rowwise, n=7, k=4 (mixed leading zeros)', function t() {
	// V is 4x7 with row-wise reflectors, backward direction. K=4 so that
	// the backward rowwise leading-zero scan has multiple iterations.
	// Row 2 has V(2,0) = nonzero (triggers break at line 265-266)
	// Row 3 has V(3,0) = 0, V(3,1) = 0 (triggers lastv = jj+1 at line 267-268, covered already)
	// Col-major: V(i,j) = complex index i + j*4
	const V = new Complex128Array( [
		// col 0: V(0,0)=0.1, V(1,0)=0, V(2,0)=0.3+0.2i (NONZERO!), V(3,0)=0
		0.1, 0.0,  0.0, 0.0,  0.3, 0.2,  0.0, 0.0,
		// col 1: V(0,1)=-0.2, V(1,1)=0.4, V(2,1)=-0.1+0.5i, V(3,1)=0
		-0.2, 0.0,  0.4, 0.0,  -0.1, 0.5,  0.0, 0.0,
		// col 2: V(0,2)=0.5, V(1,2)=-0.2, V(2,2)=0.6, V(3,2)=0.7-0.1i
		0.5, 0.0,  -0.2, 0.0,  0.6, 0.0,  0.7, -0.1,
		// col 3 (N-K+0=3): V(0,3)=1, V(1,3)=0.2, V(2,3)=-0.4, V(3,3)=0.3
		1.0, 0.0,  0.2, 0.0,  -0.4, 0.0,  0.3, 0.0,
		// col 4 (N-K+1=4): V(0,4)=0, V(1,4)=1, V(2,4)=0.2, V(3,4)=-0.5
		0.0, 0.0,  1.0, 0.0,  0.2, 0.0,  -0.5, 0.0,
		// col 5 (N-K+2=5): V(0,5)=0, V(1,5)=0, V(2,5)=1, V(3,5)=0.1+0.3i
		0.0, 0.0,  0.0, 0.0,  1.0, 0.0,  0.1, 0.3,
		// col 6 (N-K+3=6): V(0,6)=0, V(1,6)=0, V(2,6)=0, V(3,6)=1
		0.0, 0.0,  0.0, 0.0,  0.0, 0.0,  1.0, 0.0
	]);
	const tau = new Complex128Array( [ 1.1, 0.2,  1.3, -0.1,  1.6, 0.5,  0.8, -0.2 ] );
	const T = new Complex128Array( 16 );

	zlarft( 'backward', 'rowwise', 7, 4, V, 1, 4, 0, tau, 1, 0, T, 1, 4, 0 );

	const Tv = reinterpret( T, 0 );
	// Verify T diagonals = tau
	assert.strictEqual( Tv[ 0 ], 1.1, 'T(0,0) re = tau(0) re' );
	assert.strictEqual( Tv[ 1 ], 0.2, 'T(0,0) im = tau(0) im' );
	// T(1,1) at Float64 index 2 + 1*8 = 10
	assert.strictEqual( Tv[ 10 ], 1.3, 'T(1,1) re = tau(1) re' );
	assert.strictEqual( Tv[ 11 ], -0.1, 'T(1,1) im = tau(1) im' );
	// T(2,2) at Float64 index 4 + 2*8 = 20
	assert.strictEqual( Tv[ 20 ], 1.6, 'T(2,2) re = tau(2) re' );
	assert.strictEqual( Tv[ 21 ], 0.5, 'T(2,2) im = tau(2) im' );
	// T(3,3) at Float64 index 6 + 3*8 = 30
	assert.strictEqual( Tv[ 30 ], 0.8, 'T(3,3) re = tau(3) re' );
	assert.strictEqual( Tv[ 31 ], -0.2, 'T(3,3) im = tau(3) im' );
});

test( 'zlarft: forward with trailing zeros in V column', function t() {
	// V is 4x2 where column 0 has trailing zeros (V(3,0)=0)
	const V = new Complex128Array( [
		1.0, 0.0,  0.3, 0.2,  -0.5, 0.1,  0.0, 0.0,   // col 0: last elem = 0
		0.0, 0.0,  1.0, 0.0,  0.6, -0.4,  -0.2, 0.5    // col 1: normal
	]);
	const tau = new Complex128Array( [ 1.2, -0.3,  1.5, 0.4 ] );
	const T = new Complex128Array( 6 );

	zlarft( 'forward', 'columnwise', 4, 2, V, 1, 4, 0, tau, 1, 0, T, 1, 3, 0 );

	const Tv = reinterpret( T, 0 );
	// T(0,0) should be tau(0)
	assert.strictEqual( Tv[ 0 ], 1.2, 'T(0,0) re = tau(0) re' );
	assert.strictEqual( Tv[ 1 ], -0.3, 'T(0,0) im = tau(0) im' );
	// T(1,1) should be tau(1)
	const t11 = 2 + 6; // index: 1*st1 + 1*st2 = 1*2 + 1*6 = 8
	assert.strictEqual( Tv[ t11 ], 1.5, 'T(1,1) re = tau(1) re' );
	assert.strictEqual( Tv[ t11 + 1 ], 0.4, 'T(1,1) im = tau(1) im' );
});

test( 'zlarft: K=0 quick return leaves T untouched', function t() {
	const V = new Complex128Array( 4 );
	const tau = new Complex128Array( 1 );
	const T = new Complex128Array( [ 99.0, 98.0 ] );
	const Tv = reinterpret( T, 0 );
	zlarft( 'forward', 'columnwise', 4, 0, V, 1, 4, 0, tau, 1, 0, T, 1, 1, 0 );
	assert.strictEqual( Tv[ 0 ], 99.0 );
	assert.strictEqual( Tv[ 1 ], 98.0 );
});

test( 'zlarft: N=1 with K=2 sets only T(0,0) = TAU(0)', function t() {
	const V = new Complex128Array( 2 );
	const tau = new Complex128Array( [ 1.5, -0.25, 1.25, 0.5 ] );
	const T = new Complex128Array( [ 7, 7, 7, 7, 7, 7, 7, 7 ] );
	zlarft( 'forward', 'rowwise', 1, 2, V, 1, 2, 0, tau, 1, 0, T, 1, 2, 0 );
	assert.deepStrictEqual( Array.from( reinterpret( T, 0 ) ), [ 1.5, -0.25, 7, 7, 7, 7, 7, 7 ] );
});

/**
* Runs a recursive-split fixture case: V and TAU come from the fixture (the unit diagonal and the unused triangle of V hold 99+99i in Fortran and NaN here, so any read of them poisons T), and T is compared with the Fortran result. The same case is then repeated with V and T stored row-major at nonzero offsets, and the two results must agree bit for bit.
*
* @private
* @param {Object} tc - fixture
* @param {string} direct - direction
* @param {string} storev - storage
* @param {NonNegativeInteger} N - order of the reflectors
* @param {NonNegativeInteger} K - number of reflectors
*/
function runRecursiveCase( tc, direct, storev, N, K ) {
	const rows = ( storev === 'columnwise' ) ? N : K;
	const cols = ( storev === 'columnwise' ) ? K : N;
	const V = new Complex128Array( tc.V.map( function poison( v ) {
		return ( v === 99 ) ? NaN : v;
	} ) );
	const tau = new Complex128Array( tc.TAU );
	const T = new Complex128Array( K * K );
	const V2 = new Complex128Array( 3 + ( rows * cols ) );
	const tau2 = new Complex128Array( 1 + ( 2 * K ) );
	const T2 = new Complex128Array( 5 + ( K * K ) );
	const Vv = reinterpret( V, 0 );
	const V2v = reinterpret( V2, 0 );
	const tauv = reinterpret( tau, 0 );
	const tau2v = reinterpret( tau2, 0 );
	let Tv;
	let T2v;
	let a;
	let b;
	let i;
	let j;

	zlarft( direct, storev, N, K, V, 1, rows, 0, tau, 1, 0, T, 1, K, 0 );
	Tv = reinterpret( T, 0 );
	assertArrayClose( Array.from( Tv ), tc.T, 'T' );

	// Row-major V and T at nonzero offsets, TAU with stride 2:
	for ( i = 0; i < rows; i++ ) {
		for ( j = 0; j < cols; j++ ) {
			a = 2 * ( 3 + ( i * cols ) + j );
			b = 2 * ( i + ( j * rows ) );
			V2v[ a ] = Vv[ b ];
			V2v[ a + 1 ] = Vv[ b + 1 ];
		}
	}
	for ( i = 0; i < K; i++ ) {
		tau2v[ 2 * ( 1 + ( 2 * i ) ) ] = tauv[ 2 * i ];
		tau2v[ ( 2 * ( 1 + ( 2 * i ) ) ) + 1 ] = tauv[ ( 2 * i ) + 1 ];
	}
	zlarft( direct, storev, N, K, V2, cols, 1, 3, tau2, 2, 1, T2, K, 1, 5 );
	T2v = reinterpret( T2, 0 );
	for ( i = 0; i < K; i++ ) {
		for ( j = 0; j < K; j++ ) {
			a = 2 * ( 5 + ( i * K ) + j );
			b = 2 * ( i + ( j * K ) );
			assert.ok( Object.is( T2v[ a ], Tv[ b ] ) && Object.is( T2v[ a + 1 ], Tv[ b + 1 ] ), 'layout mismatch at (' + i + ',' + j + ')' );
		}
	}
}

test( 'zlarft: recursive split, fwd col 9x5', function t() {
	runRecursiveCase( zlarftRecFwdCol9x5, 'forward', 'columnwise', 9, 5 );
});

test( 'zlarft: recursive split, fwd row 9x5', function t() {
	runRecursiveCase( zlarftRecFwdRow9x5, 'forward', 'rowwise', 9, 5 );
});

test( 'zlarft: recursive split, bwd col 9x5', function t() {
	runRecursiveCase( zlarftRecBwdCol9x5, 'backward', 'columnwise', 9, 5 );
});

test( 'zlarft: recursive split, bwd row 9x5', function t() {
	runRecursiveCase( zlarftRecBwdRow9x5, 'backward', 'rowwise', 9, 5 );
});

test( 'zlarft: recursive split, fwd col 11x8', function t() {
	runRecursiveCase( zlarftRecFwdCol11x8, 'forward', 'columnwise', 11, 8 );
});

test( 'zlarft: recursive split, fwd row 11x8', function t() {
	runRecursiveCase( zlarftRecFwdRow11x8, 'forward', 'rowwise', 11, 8 );
});

test( 'zlarft: recursive split, bwd col 11x8', function t() {
	runRecursiveCase( zlarftRecBwdCol11x8, 'backward', 'columnwise', 11, 8 );
});

test( 'zlarft: recursive split, bwd row 11x8', function t() {
	runRecursiveCase( zlarftRecBwdRow11x8, 'backward', 'rowwise', 11, 8 );
});

test( 'zlarft: recursive split, fwd col 17x13', function t() {
	runRecursiveCase( zlarftRecFwdCol17x13, 'forward', 'columnwise', 17, 13 );
});

test( 'zlarft: recursive split, fwd row 17x13', function t() {
	runRecursiveCase( zlarftRecFwdRow17x13, 'forward', 'rowwise', 17, 13 );
});

test( 'zlarft: recursive split, bwd col 17x13', function t() {
	runRecursiveCase( zlarftRecBwdCol17x13, 'backward', 'columnwise', 17, 13 );
});

test( 'zlarft: recursive split, bwd row 17x13', function t() {
	runRecursiveCase( zlarftRecBwdRow17x13, 'backward', 'rowwise', 17, 13 );
});
