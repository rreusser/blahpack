/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import uniform from '@stdlib/random/array/uniform/lib/index.js';
import pow from '@stdlib/math/base/special/pow/lib/index.js';
import { format } from '../../../util.js';
import pkgJson from './../package.json' with { type: 'json' };
import dlasq5 from './../lib/strided.js';


// VARIABLES //

const pkg = pkgJson.name;
const EPS = 2.220446049250313e-16;
/** @type {{ dtype: 'float64' }} */
const options = {
	'dtype': 'float64'
};


// FUNCTIONS //

/**
* Creates a benchmark function.
*
* @private
* @param {PositiveInteger} len - array length
* @returns {Function} benchmark function
*/
function createBenchmark( len ) {
	let k;

	// Positive qd array (ping-pong layout, pp = 0) of a problem of order `len`:
	const N = len;
	const q = uniform( N, 1.0, 2.0, options );
	const e = uniform( N, 0.01, 0.1, options );
	const z = new Float64Array( 4 * N );
	for ( k = 0; k < N; k++ ) {
		z[ 4 * k ] = q[ k ] + ( N - k );
		z[ ( 4 * k ) + 1 ] = z[ 4 * k ];
		z[ ( 4 * k ) + 2 ] = ( k < N - 1 ) ? e[ k ] : 0.0;
		z[ ( 4 * k ) + 3 ] = z[ ( 4 * k ) + 2 ];
	}
	return benchmark;

	/**
	* Benchmark function.
	*
	* @private
	* @param {Benchmark} b - benchmark instance
	*/
	function benchmark( b ) {
		const dmin = new Float64Array( 1 );
		const dmin1 = new Float64Array( 1 );
		const dmin2 = new Float64Array( 1 );
		const dn = new Float64Array( 1 );
		const dnm1 = new Float64Array( 1 );
		const dnm2 = new Float64Array( 1 );
		const tau = new Float64Array( 1 );
		let y, i;

		b.tic();
		for ( i = 0; i < b.iterations; i++ ) {
			dlasq5( 0, N - 1, z, 1, 0, 0, tau, 0.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
			y = {
				'dmin': dmin[ 0 ],
				'dmin1': dmin1[ 0 ],
				'dmin2': dmin2[ 0 ],
				'dn': dn[ 0 ],
				'dnm1': dnm1[ 0 ],
				'dnm2': dnm2[ 0 ]
			};
			if ( Number.isNaN( y.dmin ) ) {
				b.fail( 'should not return NaN' );
			}
		}
		b.toc();
		if ( Number.isNaN( y.dmin ) ) {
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
		bench( format( '%s:strided:len=%d', pkg, len ), f );
	}
}

main();
