/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*/

import test from 'node:test';
import assert from 'node:assert/strict';
import cmplx from './cmplx.js';
// The query keeps bin/exact-mode.mjs from resolving this import to mixed-exact.js: both files are tested in either mode.
import fast from './mixed.js?componentwise';
import exact from './mixed-exact.js';


// TESTS //

test( 'mixed.js and mixed-exact.js export the same functions, and say which they are', function t() {
	assert.deepEqual( Object.keys( fast ), Object.keys( exact ) );
	assert.equal( fast.exact, false );
	assert.equal( exact.exact, true );
});

test( 'mixed.js is componentwise, and gives the same bits as mixed-exact.js wherever the result is nonzero and every operand finite (ticket 0152)', function t() {
	const vals = [ 0.0, -0.0, 1.0, -1.0, 0.5, -3.0, 1e-310, -1e-310, 1e300, -1e300, 0.1, 7.25 ];
	const a = new Float64Array( 2 );
	const b = new BigUint64Array( a.buffer );
	let n = 0;
	vals.forEach( function r( x ) {
		vals.forEach( function i( y ) {
			vals.forEach( function d( z ) {
				const pairs = [
					[ fast.rmulRe( z, x, y ), exact.rmulRe( z, x, y ), x * z ],
					[ fast.rmulIm( z, x, y ), exact.rmulIm( z, x, y ), y * z ],
					[ fast.rdivRe( x, y, z ), exact.rdivRe( x, y, z ), x / z ],
					[ fast.rdivIm( x, y, z ), exact.rdivIm( x, y, z ), y / z ]
				];
				pairs.forEach( function check( p ) {
					assert.ok( Object.is( p[ 0 ], p[ 2 ] ) );
					if ( p[ 0 ] !== 0.0 && Number.isFinite( p[ 0 ] ) ) {
						a[ 0 ] = p[ 0 ];
						a[ 1 ] = p[ 1 ];
						assert.ok( b[ 0 ] === b[ 1 ], 'nonzero result differs: ' + p[ 0 ] + ' vs ' + p[ 1 ] );
						n += 1;
					}
				});
			});
		});
	});
	assert.ok( n > 4000 );

	// They differ in the sign of a zero part, and in Inf against NaN.
	assert.ok( Object.is( fast.rmulIm( 0.5, 2.0, -0.0 ), -0.0 ) && Object.is( exact.rmulIm( 0.5, 2.0, -0.0 ), 0.0 ) );
	assert.equal( fast.rmulIm( 2.0, Infinity, 1.0 ), 2.0 );
	assert.ok( Number.isNaN( exact.rmulIm( 2.0, Infinity, 1.0 ) ) );
});

test( 'mixed-exact rmulRe, rmulIm: a real times a complex keeps gfortran\'s +0, where componentwise multiplication gives -0 (ticket 0152)', function t() {
	// gfortran: DIMAG( 0.5D0 * DCMPLX( 2D0, -0D0 ) ) is +0
	assert.equal( exact.rmulRe( 0.5, 2.0, -0.0 ), 1.0 );
	assert.ok( Object.is( exact.rmulIm( 0.5, 2.0, -0.0 ), 0.0 ) );
	assert.ok( Object.is( exact.rmulIm( 0.5, -2.0, -0.0 ), -0.0 ) );
	assert.ok( Object.is( exact.rmulRe( 0.5, -0.0, 3.0 ), -0.0 ) );
	assert.ok( Object.is( exact.rmulRe( -0.5, 0.0, -3.0 ), 0.0 ) );
});

test( 'mixed-exact rmulRe, rmulIm, rdivRe, rdivIm match gfortran bit for bit, signed zeros, Inf and NaN included (ticket 0152)', function t() {
	// gfortran -O2 -ffp-contract=off (as test/run_fortran.sh), operands read at run time: for each
	// ( r, xr, xi ), the hex bits of r*z, z/r and r-z with z = DCMPLX( xr, xi ).
	const rows = [
		[ 0.5, 2, -0, '3FF0000000000000 0000000000000000 4010000000000000 8000000000000000 BFF8000000000000 0000000000000000' ],
		[ -0.5, 0, -3, '0000000000000000 3FF8000000000000 8000000000000000 4018000000000000 BFE0000000000000 4008000000000000' ],
		[ 2, Infinity, 1, '7FF0000000000000 7FF8000000000000 7FF0000000000000 7FF8000000000000 FFF0000000000000 BFF0000000000000' ],
		[ 2, 1, Infinity, '7FF8000000000000 7FF0000000000000 7FF8000000000000 7FF0000000000000 3FF0000000000000 FFF0000000000000' ],
		[ -0, -1, 0, '0000000000000000 8000000000000000 7FF8000000000000 7FF8000000000000 3FF0000000000000 0000000000000000' ],
		[ Infinity, 1, 0, '7FF0000000000000 7FF8000000000000 0000000000000000 0000000000000000 7FF0000000000000 0000000000000000' ],
		[ 2, NaN, 1, '7FF8000000000000 7FF8000000000000 7FF8000000000000 7FF8000000000000 7FF8000000000000 BFF0000000000000' ],
		[ -3, -0, -0, '0000000000000000 0000000000000000 8000000000000000 0000000000000000 C008000000000000 0000000000000000' ],
		[ -2, 1, -0, 'C000000000000000 0000000000000000 BFE0000000000000 8000000000000000 C008000000000000 0000000000000000' ],
		[ 2, -0, 1, '8000000000000000 4000000000000000 0000000000000000 3FE0000000000000 4000000000000000 BFF0000000000000' ]
	];
	const f = new Float64Array( 1 );
	const u = new BigUint64Array( f.buffer );
	// A NaN that an operation creates carries the processor's sign (arm64, where the table was made: 7FF8...; x86:
	// FFF8...), so NaN entries compare as NaN.
	function hex( v ) {
		if ( Number.isNaN( v ) ) {
			return 'NaN';
		}
		f[ 0 ] = v;
		return u[ 0 ].toString( 16 ).toUpperCase().padStart( 16, '0' );
	}
	function canon( s ) {
		return s.split( ' ' ).map( function c( h ) {
			return ( /^[7F]FF[89A-F]/.test( h ) || ( /^[7F]FF/.test( h ) && h.slice( 3 ) !== '0000000000000' ) ) ? 'NaN' : h;
		}).join( ' ' );
	}
	rows.forEach( function check( row ) {
		const r = row[ 0 ];
		const xr = row[ 1 ];
		const xi = row[ 2 ];
		const got = [
			exact.rmulRe( r, xr, xi ), exact.rmulIm( r, xr, xi ),
			exact.rdivRe( xr, xi, r ), exact.rdivIm( xr, xi, r ),
			r - xr, 0.0 - xi
		].map( hex ).join( ' ' );
		assert.equal( got, canon( row[ 3 ] ), 'r = ' + r + ', z = ( ' + xr + ', ' + xi + ' )' );
	});
	// The componentwise forms differ: ( -0 + 1i ) / 2 has real part +0 in gfortran.
	assert.ok( Object.is( -0.0 / 2.0, -0.0 ) && Object.is( exact.rdivRe( -0.0, 1.0, 2.0 ), 0.0 ) );
});

test( 'mixed-exact rdivRe, rdivIm equal cdivTo( out, 0, xr, xi, d, 0.0 ) bit for bit', function t() {
	const vals = [ 0.0, -0.0, 1.0, -1.0, 0.5, -3.0, 1e-310, -1e-310, 1e300, -1e300, Infinity, -Infinity, NaN ];
	const out = new Float64Array( 2 );
	const a = new Float64Array( 2 );
	const b = new BigUint64Array( a.buffer );
	const o = new BigUint64Array( out.buffer );
	let n = 0;
	vals.forEach( function xr( x ) {
		vals.forEach( function xi( y ) {
			vals.forEach( function den( d ) {
				cmplx.divTo( out, 0, x, y, d, 0.0 );
				a[ 0 ] = exact.rdivRe( x, y, d );
				a[ 1 ] = exact.rdivIm( x, y, d );
				assert.ok( b[ 0 ] === o[ 0 ] && b[ 1 ] === o[ 1 ], '( ' + x + ', ' + y + ' ) / ' + d );
				n += 1;
			});
		});
	});
	assert.equal( n, 2197 );
});
