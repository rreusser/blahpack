/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zgttrf from './../../zgttrf/lib/strided.js';
import zgtcon from './../lib/strided.js';


// FIXTURES //

import tridiag1norm from './fixtures/tridiag_1norm.json' with { type: 'json' };
import tridiagInorm from './fixtures/tridiag_inorm.json' with { type: 'json' };
import nZero from './fixtures/n_zero.json' with { type: 'json' };
import nOne from './fixtures/n_one.json' with { type: 'json' };
import anormZero from './fixtures/anorm_zero.json' with { type: 'json' };
import complex4x41norm from './fixtures/complex_4x4_1norm.json' with { type: 'json' };


// FUNCTIONS //

function close( got, expected, tol ) {
	return Math.abs( got - expected ) <= tol * ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
}

// LAPACK's "complex absolute value": |re| + |im|
function cabs1( re, im ) {
	return Math.abs( re ) + Math.abs( im );
}

// Build a packed real Float64Array of length 2*len from re/im arrays.
function packComplex( re, im ) {
	let i;
	const out = new Float64Array( 2 * re.length );
	for ( i = 0; i < re.length; i++ ) {
		out[ ( 2 * i ) ] = re[ i ];
		out[ ( 2 * i ) + 1 ] = im[ i ];
	}
	return out;
}

// One-norm of complex tridiagonal: max column sum of cabs1
function norm1Tri( DLre, DLim, Dre, Dim, DUre, DUim, N ) {
	let col, max, i;
	max = 0.0;
	for ( i = 0; i < N; i++ ) {
		col = cabs1( Dre[ i ], Dim[ i ] );
		if ( i > 0 ) {
			col += cabs1( DUre[ i - 1 ], DUim[ i - 1 ] );
		}
		if ( i < N - 1 ) {
			col += cabs1( DLre[ i ], DLim[ i ] );
		}
		if ( col > max ) {
			max = col;
		}
	}
	return max;
}

function normInfTri( DLre, DLim, Dre, Dim, DUre, DUim, N ) {
	let row, max, i;
	max = 0.0;
	for ( i = 0; i < N; i++ ) {
		row = cabs1( Dre[ i ], Dim[ i ] );
		if ( i > 0 ) {
			row += cabs1( DLre[ i - 1 ], DLim[ i - 1 ] );
		}
		if ( i < N - 1 ) {
			row += cabs1( DUre[ i ], DUim[ i ] );
		}
		if ( row > max ) {
			max = row;
		}
	}
	return max;
}


// TESTS //

test( 'main export is a function', function t() {
	assert.strictEqual( typeof zgtcon, 'function', 'main export is a function' );
});

test( 'zgtcon: throws TypeError for invalid norm', function t() {
	assert.throws( function throws() {
		zgtcon( 'invalid', 3, new Complex128Array( 2 ), 1, 0, new Complex128Array( 3 ), 1, 0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Int32Array( 3 ), 1, 0, 1.0, new Float64Array( 1 ), new Complex128Array( 6 ), 1, 0 );
	}, TypeError );
});

test( 'zgtcon: throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zgtcon( 'one-norm', -1, new Complex128Array( 2 ), 1, 0, new Complex128Array( 3 ), 1, 0, new Complex128Array( 2 ), 1, 0, new Complex128Array( 1 ), 1, 0, new Int32Array( 3 ), 1, 0, 1.0, new Float64Array( 1 ), new Complex128Array( 6 ), 1, 0 );
	}, RangeError );
});

test( 'zgtcon: N=0 quick return (rcond=1)', function t() {
	const rcond = new Float64Array( 1 );
	const info = zgtcon( 'one-norm', 0, new Complex128Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, 0.0, rcond, new Complex128Array( 0 ), 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 1.0 );
});

test( 'zgtcon: anorm=0 returns rcond=0', function t() {
	const N = 3;
	const DL = new Complex128Array( packComplex( [ 1.0, 1.0 ], [ 0.0, 0.0 ] ) );
	const D = new Complex128Array( packComplex( [ 4.0, 4.0, 4.0 ], [ 1.0, 1.0, 1.0 ] ) );
	const DU = new Complex128Array( packComplex( [ 1.0, 1.0 ], [ 0.0, 0.0 ] ) );
	const DU2 = new Complex128Array( N - 2 );
	const IPIV = new Int32Array( N );
	zgttrf( N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const work = new Complex128Array( 2 * N );
	const info = zgtcon( 'one-norm', N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, 0.0, rcond, work, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'zgtcon: zero diagonal element returns rcond=0', function t() {
	const N = 3;
	const DL = new Complex128Array( packComplex( [ 0.5, 0.5 ], [ 0.0, 0.0 ] ) );
	const D = new Complex128Array( packComplex( [ 4.0, 0.0, 4.0 ], [ 1.0, 0.0, 1.0 ] ) );
	const DU = new Complex128Array( packComplex( [ 1.0, 1.0 ], [ 0.0, 0.0 ] ) );
	const DU2 = new Complex128Array( 1 );
	const IPIV = new Int32Array( N );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const work = new Complex128Array( 2 * N );
	const info = zgtcon( 'one-norm', N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, 6.0, rcond, work, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.strictEqual( rcond[ 0 ], 0.0 );
});

test( 'zgtcon: tridiag_1norm', function t() {
	const tc = tridiag1norm;
	const N = 5;
	const DLre = [ -1.0, -1.0, -1.0, -1.0 ];
	const DLim = [ 0.0, 0.0, 0.0, 0.0 ];
	const Dre = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const Dim = [ 1.0, 1.0, 1.0, 1.0, 1.0 ];
	const DUre = [ -1.0, -1.0, -1.0, -1.0 ];
	const DUim = [ 0.0, 0.0, 0.0, 0.0 ];
	const DL = new Complex128Array( packComplex( DLre, DLim ) );
	const D = new Complex128Array( packComplex( Dre, Dim ) );
	const DU = new Complex128Array( packComplex( DUre, DUim ) );
	const DU2 = new Complex128Array( N - 2 );
	const IPIV = new Int32Array( N );
	assert.strictEqual( norm1Tri( DLre, DLim, Dre, Dim, DUre, DUim, N ), tc.anorm, 'anorm' );
	zgttrf( N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const info = zgtcon( 'one-norm', N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, tc.anorm, rcond, work, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.ok( close( rcond[ 0 ], tc.rcond, 1e-14 ), 'rcond: expected ' + tc.rcond + ', got ' + rcond[ 0 ] );
});

test( 'zgtcon: tridiag_Inorm', function t() {
	const tc = tridiagInorm;
	const N = 5;
	const DLre = [ -1.0, -1.0, -1.0, -1.0 ];
	const DLim = [ 0.0, 0.0, 0.0, 0.0 ];
	const Dre = [ 4.0, 4.0, 4.0, 4.0, 4.0 ];
	const Dim = [ 1.0, 1.0, 1.0, 1.0, 1.0 ];
	const DUre = [ -1.0, -1.0, -1.0, -1.0 ];
	const DUim = [ 0.0, 0.0, 0.0, 0.0 ];
	const DL = new Complex128Array( packComplex( DLre, DLim ) );
	const D = new Complex128Array( packComplex( Dre, Dim ) );
	const DU = new Complex128Array( packComplex( DUre, DUim ) );
	const DU2 = new Complex128Array( N - 2 );
	const IPIV = new Int32Array( N );
	assert.strictEqual( normInfTri( DLre, DLim, Dre, Dim, DUre, DUim, N ), tc.anorm, 'anorm' );
	zgttrf( N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const info = zgtcon( 'inf-norm', N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, tc.anorm, rcond, work, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.ok( close( rcond[ 0 ], tc.rcond, 1e-14 ), 'rcond: expected ' + tc.rcond + ', got ' + rcond[ 0 ] );
});

test( 'zgtcon: n_zero', function t() {
	const tc = nZero;
	const rcond = new Float64Array( 1 );
	const info = zgtcon( 'one-norm', 0, new Complex128Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0, new Complex128Array( 0 ), 1, 0, new Int32Array( 0 ), 1, 0, 0.0, rcond, new Complex128Array( 0 ), 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
});

test( 'zgtcon: n_one', function t() {
	const tc = nOne;
	const N = 1;
	const DL = new Complex128Array( 0 );
	const D = new Complex128Array( packComplex( [ 3.0 ], [ 1.0 ] ) );
	const DU = new Complex128Array( 0 );
	const DU2 = new Complex128Array( 0 );
	const IPIV = new Int32Array( N );
	zgttrf( N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const info = zgtcon( 'one-norm', N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, 4.0, rcond, work, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.ok( close( rcond[ 0 ], tc.rcond, 1e-14 ), 'rcond: expected ' + tc.rcond + ', got ' + rcond[ 0 ] );
});

test( 'zgtcon: anorm_zero', function t() {
	const tc = anormZero;
	const N = 5;
	const DL = new Complex128Array( packComplex( [ -1.0, -1.0, -1.0, -1.0 ], [ 0.0, 0.0, 0.0, 0.0 ] ) );
	const D = new Complex128Array( packComplex( [ 4.0, 4.0, 4.0, 4.0, 4.0 ], [ 1.0, 1.0, 1.0, 1.0, 1.0 ] ) );
	const DU = new Complex128Array( packComplex( [ -1.0, -1.0, -1.0, -1.0 ], [ 0.0, 0.0, 0.0, 0.0 ] ) );
	const DU2 = new Complex128Array( N - 2 );
	const IPIV = new Int32Array( N );
	zgttrf( N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	rcond[ 0 ] = 0.5;
	const work = new Complex128Array( 2 * N );
	const info = zgtcon( 'one-norm', N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, 0.0, rcond, work, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
});

test( 'zgtcon: complex_4x4_1norm', function t() {
	const tc = complex4x41norm;
	const N = 4;
	const DLre = [ 2.0, 1.0, 0.5 ];
	const DLim = [ 1.0, 3.0, 0.5 ];
	const Dre = [ 5.0, 6.0, 7.0, 4.0 ];
	const Dim = [ 2.0, 1.0, 3.0, 2.0 ];
	const DUre = [ 1.0, 2.0, 1.5 ];
	const DUim = [ 0.5, 1.0, 0.5 ];
	const DL = new Complex128Array( packComplex( DLre, DLim ) );
	const D = new Complex128Array( packComplex( Dre, Dim ) );
	const DU = new Complex128Array( packComplex( DUre, DUim ) );
	const DU2 = new Complex128Array( N - 2 );
	const IPIV = new Int32Array( N );
	assert.strictEqual( norm1Tri( DLre, DLim, Dre, Dim, DUre, DUim, N ), tc.anorm, 'anorm' );
	zgttrf( N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const info = zgtcon( 'one-norm', N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, tc.anorm, rcond, work, 1, 0 );
	assert.strictEqual( info, tc.info, 'info' );
	assert.ok( close( rcond[ 0 ], tc.rcond, 1e-14 ), 'rcond: expected ' + tc.rcond + ', got ' + rcond[ 0 ] );
});

test( 'zgtcon: 7x7 inf-norm exercises full reverse-comm', function t() {
	const N = 7;
	const DLre = [ -1.0, -1.0, -1.0, -1.0, -1.0, -1.0 ];
	const DLim = [ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ];
	const Dre = [ 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0 ];
	const Dim = [ 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5 ];
	const DUre = [ -1.0, -1.0, -1.0, -1.0, -1.0, -1.0 ];
	const DUim = [ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ];
	const DL = new Complex128Array( packComplex( DLre, DLim ) );
	const D = new Complex128Array( packComplex( Dre, Dim ) );
	const DU = new Complex128Array( packComplex( DUre, DUim ) );
	const DU2 = new Complex128Array( N - 2 );
	const IPIV = new Int32Array( N );
	const anorm = normInfTri( DLre, DLim, Dre, Dim, DUre, DUim, N );
	zgttrf( N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const info = zgtcon( 'inf-norm', N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});

test( 'zgtcon: 6x6 one-norm exercises kase=1 path', function t() {
	const N = 6;
	const DLre = [ 0.5, -0.5, 0.5, -0.5, 0.5 ];
	const DLim = [ 0.25, 0.5, -0.25, 0.5, -0.25 ];
	const Dre = [ 4.0, 5.0, 6.0, 5.0, 4.0, 3.0 ];
	const Dim = [ 1.0, -1.0, 2.0, -2.0, 1.0, 1.0 ];
	const DUre = [ -1.0, 1.0, -0.5, 0.75, -0.5 ];
	const DUim = [ 0.0, 0.0, 0.5, 0.0, -0.5 ];
	const DL = new Complex128Array( packComplex( DLre, DLim ) );
	const D = new Complex128Array( packComplex( Dre, Dim ) );
	const DU = new Complex128Array( packComplex( DUre, DUim ) );
	const DU2 = new Complex128Array( N - 2 );
	const IPIV = new Int32Array( N );
	const anorm = norm1Tri( DLre, DLim, Dre, Dim, DUre, DUim, N );
	zgttrf( N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0 );
	const rcond = new Float64Array( 1 );
	const work = new Complex128Array( 2 * N );
	const info = zgtcon( 'one-norm', N, DL, 1, 0, D, 1, 0, DU, 1, 0, DU2, 1, 0, IPIV, 1, 0, anorm, rcond, work, 1, 0 );
	assert.strictEqual( info, 0 );
	assert.ok( rcond[ 0 ] > 0.0 && rcond[ 0 ] <= 1.0 );
});
