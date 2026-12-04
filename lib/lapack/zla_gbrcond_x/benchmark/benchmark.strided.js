/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable camelcase, max-len, no-mixed-operators, require-jsdoc, stdlib/jsdoc-private-annotation */

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zgbtrf from './../../zgbtrf/lib/base.js';
import zla_gbrcond_x from './../lib/strided.js';


// VARIABLES //

const pkg = pkgJson.name;



// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} N - matrix order
* @returns {Function} benchmark function
*/
function createBenchmark( N ) {
	let i;

	const KL = 1;
	const KU = 1;
	const LDAB = KL + KU + 1;
	const LDAFB = ( 2 * KL ) + KU + 1;
	const AB = new Complex128Array( LDAB * N );
	const AFB = new Complex128Array( LDAFB * N );
	const IPIV = new Int32Array( N );
	const x = new Complex128Array( N );
	const WORK = new Complex128Array( 2 * N );
	const RWORK = new Float64Array( N );
	const abv = new Float64Array( AB.buffer );
	const afbv = new Float64Array( AFB.buffer );
	const xv = new Float64Array( x.buffer );

	for ( i = 0; i < N; i++ ) {
		abv[ 2 * ( 1 + ( i * LDAB ) ) ] = 4.0;
		abv[ ( 2 * ( 1 + ( i * LDAB ) ) ) + 1 ] = 1.0;
		afbv[ 2 * ( 2 + ( i * LDAFB ) ) ] = 4.0;
		afbv[ ( 2 * ( 2 + ( i * LDAFB ) ) ) + 1 ] = 1.0;
		xv[ 2 * i ] = 1.0;
		xv[ ( 2 * i ) + 1 ] = 0.5;
	}
	zgbtrf( N, N, KL, KU, AFB, 1, LDAFB, 0, IPIV, 1, 0 );

	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let y, j;

		b.tic();
		for ( j = 0; j < b.iterations; j++ ) {
			y = zla_gbrcond_x( 'no-transpose', N, KL, KU, AB, 1, LDAB, 0, AFB, 1, LDAFB, 0, IPIV, 1, 0, x, 1, 0, WORK, 1, 0, RWORK, 1, 0 );
			if ( y !== y ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( y !== y ) {
			b.fail( 'should not return NaN' );
		}
		b.pass( 'benchmark finished' );
		b.end();
	}
}


// MAIN //

/**
* Main execution sequence.
*
* @private
*/
function main() {
	let len, f, i;

	const min = 1;
	const max = 3;

	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:strided:len=%d', pkg, len ), f );
	}
}

main();
