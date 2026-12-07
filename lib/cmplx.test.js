import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import real from '@stdlib/complex/float64/real/lib/index.js';
import imag from '@stdlib/complex/float64/imag/lib/index.js';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import cmplx from './cmplx.js';

// --- Scalar operations (stdlib re-exports) ---

test( 'cmplx.mul: (1+2i) * (3+4i) = (-5+10i)', function t() {
	const z = cmplx.mul( new Complex128(1, 2), new Complex128(3, 4) );
	assert.equal( real(z), -5 );
	assert.equal( imag(z), 10 );
});

test( 'cmplx.add: (1+2i) + (3+4i) = (4+6i)', function t() {
	const z = cmplx.add( new Complex128(1, 2), new Complex128(3, 4) );
	assert.equal( real(z), 4 );
	assert.equal( imag(z), 6 );
});

test( 'cmplx.sub: (5+3i) - (2+1i) = (3+2i)', function t() {
	const z = cmplx.sub( new Complex128(5, 3), new Complex128(2, 1) );
	assert.equal( real(z), 3 );
	assert.equal( imag(z), 2 );
});

test( 'cmplx.div: (4+2i) / (1+1i) = (3-1i)', function t() {
	const z = cmplx.div( new Complex128(4, 2), new Complex128(1, 1) );
	assert.ok( Math.abs( real(z) - 3 ) < 1e-15 );
	assert.ok( Math.abs( imag(z) - (-1) ) < 1e-15 );
});

test( 'cmplx.div: (1+0i) / (0+1i) = (0-1i)', function t() {
	const z = cmplx.div( new Complex128(1, 0), new Complex128(0, 1) );
	assert.ok( Math.abs( real(z) ) < 1e-15 );
	assert.ok( Math.abs( imag(z) - (-1) ) < 1e-15 );
});

test( 'cmplx.neg: -(2+3i) = (-2-3i)', function t() {
	const z = cmplx.neg( new Complex128(2, 3) );
	assert.equal( real(z), -2 );
	assert.equal( imag(z), -3 );
});

test( 'cmplx.conj: conj(3+4i) = (3-4i)', function t() {
	const z = cmplx.conj( new Complex128(3, 4) );
	assert.equal( real(z), 3 );
	assert.equal( imag(z), -4 );
});

test( 'cmplx.abs: |3+4i| = 5', function t() {
	assert.equal( cmplx.abs( new Complex128(3, 4) ), 5 );
});

test( 'cmplx.abs: |0+0i| = 0', function t() {
	assert.equal( cmplx.abs( new Complex128(0, 0) ), 0 );
});

test( 'cmplx.abs2: |3+4i|^2 = 25', function t() {
	assert.equal( cmplx.abs2( new Complex128(3, 4) ), 25 );
});

// --- Indexed operations (on Float64Array views) ---

test( 'cmplx.absAt: |3+4i| = 5', function t() {
	const arr = new Float64Array([ 3, 4, 1, 2 ]);
	assert.equal( cmplx.absAt( arr, 0 ), 5 );
});

test( 'cmplx.absAt: |0+0i| = 0', function t() {
	const arr = new Float64Array([ 0, 0 ]);
	assert.equal( cmplx.absAt( arr, 0 ), 0 );
});

test( 'cmplx.absAt, cmplx.abs: match gfortran\'s ABS of a COMPLEX*16 bit for bit (ticket 0146)', function t() {
	// gfortran's runtime ABS (libm hypot) gives 0x4BE02EEB2FBD5E1C here; the
	// scaled form mx*sqrt(1 + (mn/mx)^2) and Math.hypot give 0x...1D.
	const re = 2.6925073999222928e+57;
	const im = 1.6816266569090004e+57;
	const expected = new Float64Array( new BigUint64Array( [ 0x4BE02EEB2FBD5E1Cn ] ).buffer )[ 0 ];
	assert.equal( cmplx.absAt( new Float64Array( [ re, im ] ), 0 ), expected );
	assert.equal( cmplx.abs( new Complex128( re, im ) ), expected );
	assert.equal( cmplx.absAt( new Float64Array( [ 3e-320, 4e-320 ] ), 0 ), 5e-320 );
	assert.equal( cmplx.absAt( new Float64Array( [ 3e300, 4e300 ] ), 0 ), 5e300 );
});

test( 'cmplx.abs1At: |3| + |-4| = 7', function t() {
	const arr = new Float64Array([ 3, -4 ]);
	assert.equal( cmplx.abs1At( arr, 0 ), 7 );
});

test( 'cmplx.mulAt: (1+2i) * (3+4i) = (-5+10i)', function t() {
	const arr = new Float64Array([ 0, 0, 1, 2, 3, 4 ]);
	cmplx.mulAt( arr, 0, arr, 2, arr, 4 );
	assert.equal( arr[ 0 ], -5 );
	assert.equal( arr[ 1 ], 10 );
});

test( 'cmplx.divAt: (4+2i) / (1+1i) = (3-1i)', function t() {
	const arr = new Float64Array([ 0, 0, 4, 2, 1, 1 ]);
	cmplx.divAt( arr, 0, arr, 2, arr, 4 );
	assert.ok( Math.abs( arr[ 0 ] - 3 ) < 1e-15 );
	assert.ok( Math.abs( arr[ 1 ] - (-1) ) < 1e-15 );
});

test( 'cmplx.divAt: (1+0i) / (0+1i) = (0-1i)', function t() {
	const arr = new Float64Array([ 0, 0, 1, 0, 0, 1 ]);
	cmplx.divAt( arr, 0, arr, 2, arr, 4 );
	assert.ok( Math.abs( arr[ 0 ] ) < 1e-15 );
	assert.ok( Math.abs( arr[ 1 ] - (-1) ) < 1e-15 );
});

test( 'cmplx.absAt: works at non-zero index', function t() {
	const arr = new Float64Array([ 99, 99, 3, 4 ]);
	assert.equal( cmplx.absAt( arr, 2 ), 5 );
});

// --- The local scalar operations against the stdlib modules they replace ---

import stdMul from '@stdlib/complex/float64/base/mul/lib/index.js';
import stdAdd from '@stdlib/complex/float64/base/add/lib/index.js';
import stdSub from '@stdlib/math/base/ops/csub/lib/index.js';
import stdNeg from '@stdlib/math/base/ops/cneg/lib/index.js';
import stdConj from '@stdlib/complex/float64/conj/lib/index.js';
import stdAbs2 from '@stdlib/math/base/special/cabs2/lib/index.js';

test( 'cmplx.mul/add/sub/neg/conj/abs2 are bit-identical to the stdlib modules', function t() {
	const parts = [ 0, -0, 1, -2.5, 1e308, -1e-308, NaN, Infinity, -Infinity, 0.1, 3.3 ];
	const zs = [];
	parts.forEach( function each( a ) {
		parts.forEach( function each2( b ) {
			zs.push( new Complex128( a, b ) );
		});
	});
	const same = ( x, y, what ) => {
		if ( typeof x === 'number' ) {
			assert.ok( Object.is( x, y ), what );
			return;
		}
		assert.ok( Object.is( real( x ), real( y ) ) && Object.is( imag( x ), imag( y ) ), what );
	};
	zs.forEach( function each( z1 ) {
		same( cmplx.neg( z1 ), stdNeg( z1 ), 'neg' );
		same( cmplx.conj( z1 ), stdConj( z1 ), 'conj' );
		same( cmplx.abs2( z1 ), stdAbs2( z1 ), 'abs2' );
		[ zs[ 3 ], zs[ 17 ], zs[ 40 ], zs[ 77 ] ].forEach( function each2( z2 ) {
			same( cmplx.mul( z1, z2 ), stdMul( z1, z2 ), 'mul' );
			same( cmplx.add( z1, z2 ), stdAdd( z1, z2 ), 'add' );
			same( cmplx.sub( z1, z2 ), stdSub( z1, z2 ), 'sub' );
		});
	});
});

// --- Complex division against gfortran (ticket 0143) ---

// test/fixtures/complex_division.jsonl (test/fortran/test_complex_division.f90): per case the bit patterns of
// a, b, d, a / b, a / d (complex / real d), (1, 0) / b, real 1 / b, as gfortran -O2 computes them.
const DIVISION_CASES = fs.readFileSync( path.join( path.dirname( fileURLToPath( import.meta.url ) ), '..', 'test', 'fixtures', 'complex_division.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	const bits = new BigUint64Array( JSON.parse( line ).b.map( function big( h ) {
		return BigInt( '0x' + h );
	}) );
	return new Float64Array( bits.buffer );
});

test( 'cmplx.divTo, divAt, div: match gfortran\'s COMPLEX*16 division bit for bit (ticket 0143)', function t() {
	const out = new Float64Array( 2 );
	const q = new Float64Array( 4 );
	let z;
	let k;
	let v;
	assert.equal( DIVISION_CASES.length, 3000 );
	for ( k = 0; k < DIVISION_CASES.length; k++ ) {
		v = DIVISION_CASES[ k ];
		cmplx.divTo( out, 0, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] );
		assert.ok( Object.is( out[ 0 ], v[ 5 ] ) && Object.is( out[ 1 ], v[ 6 ] ), 'a / b, case ' + k );
		q.set( [ v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ] );
		cmplx.divAt( q, 2, q, 0, q, 2 );
		assert.ok( Object.is( q[ 2 ], v[ 5 ] ) && Object.is( q[ 3 ], v[ 6 ] ), 'divAt in place, case ' + k );
		z = cmplx.div( new Complex128( v[ 0 ], v[ 1 ] ), new Complex128( v[ 2 ], v[ 3 ] ) );
		assert.ok( Object.is( real( z ), v[ 5 ] ) && Object.is( imag( z ), v[ 6 ] ), 'div, case ' + k );
		// gfortran divides a complex by a real d as a / ( d, +0 ): componentwise
		// division would differ in the sign of a zero part.
		cmplx.divTo( out, 0, v[ 0 ], v[ 1 ], v[ 4 ], 0.0 );
		assert.ok( Object.is( out[ 0 ], v[ 7 ] ) && Object.is( out[ 1 ], v[ 8 ] ), 'a / d, case ' + k );
		cmplx.divTo( out, 0, 1.0, 0.0, v[ 2 ], v[ 3 ] );
		assert.ok( Object.is( out[ 0 ], v[ 9 ] ) && Object.is( out[ 1 ], v[ 10 ] ), '(1, 0) / b, case ' + k );
		assert.ok( Object.is( out[ 0 ], v[ 11 ] ) && Object.is( out[ 1 ], v[ 12 ] ), '1 / b, case ' + k );
	}
});


// --- Complex square root against gfortran (ticket 0149) ---

// test/fixtures/complex_abs_sqrt.jsonl (test/fortran/test_complex_abs_sqrt.f90): per case the bit patterns of
// x, y, ABS( (x, y) ), and the real and imaginary parts of SQRT( (x, y) ), as gfortran computes them.
const SQRT_CASES = fs.readFileSync( path.join( path.dirname( fileURLToPath( import.meta.url ) ), '..', 'test', 'fixtures', 'complex_abs_sqrt.jsonl' ), 'utf8' ).trim().split( '\n' ).map( function parse( line ) {
	const bits = new BigUint64Array( JSON.parse( line ).b.map( function big( h ) {
		return BigInt( '0x' + h );
	}) );
	return new Float64Array( bits.buffer );
});

test( 'cmplx.sqrtTo matches gfortran\'s COMPLEX*16 SQRT (libm csqrt) bit for bit, signed zeros and special values included (ticket 0149)', function t() {
	const out = new Float64Array( 4 );
	let k;
	let v;
	assert.equal( SQRT_CASES.length, 3681 );
	for ( k = 0; k < SQRT_CASES.length; k++ ) {
		v = SQRT_CASES[ k ];
		cmplx.sqrtTo( out, 2, v[ 0 ], v[ 1 ] );
		assert.ok( Object.is( out[ 2 ], v[ 3 ] ) && Object.is( out[ 3 ], v[ 4 ] ), 'case ' + k + ': SQRT( (' + v[ 0 ] + ', ' + v[ 1 ] + ') ) = (' + v[ 3 ] + ', ' + v[ 4 ] + '), sqrtTo gives (' + out[ 2 ] + ', ' + out[ 3 ] + ')' );
	}
});

test( 'cmplx.sqrtTo follows the sign of a zero imaginary part, as gfortran does (ticket 0149)', function t() {
	const out = new Float64Array( 2 );
	cmplx.sqrtTo( out, 0, -4.0, -0.0 );
	assert.ok( Object.is( out[ 0 ], 0.0 ) && Object.is( out[ 1 ], -2.0 ) );
	cmplx.sqrtTo( out, 0, -4.0, 0.0 );
	assert.ok( Object.is( out[ 0 ], 0.0 ) && Object.is( out[ 1 ], 2.0 ) );
	cmplx.sqrtTo( out, 0, 4.0, -0.0 );
	assert.ok( Object.is( out[ 0 ], 2.0 ) && Object.is( out[ 1 ], -0.0 ) );
	assert.equal( cmplx.sqrtTo( out, 0, 1.0, 0.0 ), out );
});

test( 'cmplx.rmulRe, rmulIm: a real times a complex keeps gfortran\'s +0, where componentwise multiplication gives -0 (ticket 0152)', function t() {
	// gfortran: DIMAG( 0.5D0 * DCMPLX( 2D0, -0D0 ) ) is +0
	assert.equal( cmplx.rmulRe( 0.5, 2.0, -0.0 ), 1.0 );
	assert.ok( Object.is( cmplx.rmulIm( 0.5, 2.0, -0.0 ), 0.0 ) );
	assert.ok( Object.is( cmplx.rmulIm( 0.5, -2.0, -0.0 ), -0.0 ) );
	assert.ok( Object.is( cmplx.rmulRe( 0.5, -0.0, 3.0 ), -0.0 ) );
	assert.ok( Object.is( cmplx.rmulRe( -0.5, 0.0, -3.0 ), 0.0 ) );
});
