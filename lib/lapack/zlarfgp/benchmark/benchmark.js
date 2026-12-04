/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { reinterpret, format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import zlarfgp from './../lib/zlarfgp.js';


// VARIABLES //

const pkg = pkgJson.name;
/** @type {{ dtype: 'float64' }} */
const options = {
	'dtype': 'float64'
};


// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} len - reflector order N
* @returns {Function} benchmark function
*/
function createBenchmark( len ) {
	const x0 = uniform( 2 * ( len - 1 ), -10.0, 10.0, options );
	const x = new Complex128Array( len - 1 );
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		let i;

		const alpha = new Complex128Array( 1 );
		const tau = new Complex128Array( 1 );
		const av = reinterpret( alpha, 0 );
		const xv = reinterpret( x, 0 );
		const tv = reinterpret( tau, 0 );

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			// Reset inputs each iteration to avoid operating on already-reflected data:
			av[ 0 ] = 2.0;
			av[ 1 ] = 1.0;
			xv.set( x0 );
			zlarfgp( len, alpha, x, 1, tau );
			if ( Number.isNaN( tv[ 0 ] ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( tv[ 0 ] ) ) {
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

	const min = 1; // 10^min
	const max = 6; // 10^max

	for ( i = min; i <= max; i++ ) {
		len = pow( 10, i );
		f = createBenchmark( len );
		bench( format( '%s:len=%d', pkg, len ), f );
	}
}

main();
