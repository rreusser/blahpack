#!/usr/bin/env node

/**
* Twin index-base check (ticket 0097).
*
* A real routine and its complex twin (`dhgeqz` and `zhgeqz`, `dtgex2` and
* `ztgex2`) take the same arguments, so a caller ports a call from one to the
* other unchanged. If a shared index argument is 0-based in one twin and
* 1-based in the other, the ported call is off by one and nothing else
* notices: dhgeqz took ILO/IHI 0-based while zhgeqz took them 1-based.
*
* A parameter's base is its `base` in `spec/<routine>.json` (0 for an index,
* CONVENTIONS S12; 1 while bin/spec-gen/index-base-pending.json lists it; absent, 1,
* for a non-index). For every
* d/z pair, each Fortran parameter the two share must have the same base.
*
* Usage:
*   node bin/twin-index-base.mjs [--check]
*
* `--check` exits 1 on any twin pair whose shared parameters differ in base.
*/

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..' );
const SPEC = path.join( ROOT, 'spec' );

/**
* Loads every routine spec that has a parameter list.
*
* @private
* @returns {Object} specs keyed by routine name
*/
function loadSpecs() {
	const out = {};
	fs.readdirSync( SPEC ).forEach( function each( f ) {
		let s;
		if ( !f.endsWith( '.json' ) ) {
			return;
		}
		s = JSON.parse( fs.readFileSync( path.join( SPEC, f ), 'utf8' ) );
		if ( Array.isArray( s.params ) ) {
			out[ f.slice( 0, -5 ) ] = s;
		}
	});
	return out;
}

/**
* Returns a parameter's index base.
*
* @private
* @param {Object} p - spec parameter
* @returns {number} base
*/
function baseOf( p ) {
	return ( p.base === void 0 ) ? 1 : p.base;
}

/**
* Lists the shared parameters of each d/z twin pair whose bases differ.
*
* @private
* @param {Object} specs - specs keyed by routine name
* @returns {Object} pair count and mismatch descriptions
*/
function compare( specs ) {
	const bad = [];
	let pairs = 0;
	Object.keys( specs ).sort().forEach( function each( r ) {
		let zp;
		let z;
		if ( r[ 0 ] !== 'd' ) {
			return;
		}
		z = 'z' + r.slice( 1 );
		if ( !specs[ z ] ) {
			return;
		}
		pairs += 1;
		zp = {};
		specs[ z ].params.forEach( function index( p ) {
			zp[ p.fortran ] = p;
		});
		specs[ r ].params.forEach( function check( p ) {
			const q = zp[ p.fortran ];
			if ( q && baseOf( p ) !== baseOf( q ) ) {
				bad.push( r + ' ' + p.fortran + ' is ' + baseOf( p ) + '-based, ' + z + ' ' + q.fortran + ' is ' + baseOf( q ) + '-based' );
			}
		});
	});
	return {
		'pairs': pairs,
		'bad': bad
	};
}

/**
* Main entry point.
*
* @private
*/
function main() {
	const check = process.argv.includes( '--check' );
	const res = compare( loadSpecs() );
	res.bad.forEach( function report( line ) {
		console.log( '  ' + line );
	});
	console.log( res.pairs + ' d/z twin pairs; ' + res.bad.length + ' shared parameters differ in index base' );
	if ( check && res.bad.length ) {
		console.log( 'Make the twins agree (the reference\'s 1-based index unless both have a reason; ticket 0097).' );
		process.exitCode = 1;
	}
}

main();
