#!/usr/bin/env node

/**
* Index-base check (CONVENTIONS S12, ticket 0174).
*
* Every index in the JS API is 0-based, scalar arguments included. The spec
* marks each scalar index `index: true` (`INDEX_SCALARS` in
* `bin/spec-gen/build.cjs`) with `base: 0`, or with `base: 1` while its
* routine is listed in `bin/spec-gen/index-base-pending.json`, the routines not yet
* converted. This check fails when:
*
* -   the pending list names a routine or argument that is not a scalar index
*     in that routine's spec (a typo, or a stale entry);
* -   the pending list gains an entry that `origin/main`'s does not have, so
*     no new 1-based index gets in (it only shrinks as routines convert);
* -   an int32 scalar argument whose reference text calls it an index or a
*     position is not classified (add it to `INDEX_SCALARS`, or to
*     `NOT_INDEX` below with the reason).
*
* `INFO` is a status code, not an index: it keeps the reference's values,
* and the generated "Status codes" section of each README says that a
* position it names is 1-based.
*
* Usage:
*   node bin/index-base.mjs [--check]
*/

import fs from 'node:fs';
import path from 'node:path';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..' );
const SPEC = path.join( ROOT, 'spec' );
const PENDING = 'bin/spec-gen/index-base-pending.json';

// int32 scalars whose reference text reads like an index but which are not.
const NOT_INDEX = {
	'dlaed2.N1': 'the size of the leading subproblem (its last eigenvalue is at N1 because the first is at 1)'
};

const INDEXISH = /\bindex\b|\bposition\b|\b(first|last) (row|column|eigenvalue)\b/i;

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
* Reads `origin/main`'s pending list, or null when it is not available.
*
* @private
* @returns {(Object|null)} routine → argument names
*/
function mainPending() {
	try {
		return JSON.parse( execFileSync( 'git', [ 'show', 'origin/main:' + PENDING ], { 'cwd': ROOT, 'encoding': 'utf8', 'stdio': [ 'ignore', 'pipe', 'ignore' ] } ) ).routines;
	} catch ( err ) {
		return null;
	}
}

/**
* Runs the check.
*
* @private
* @returns {number} exit code
*/
function main() {
	const check = process.argv.includes( '--check' );
	const specs = loadSpecs();
	const pending = JSON.parse( fs.readFileSync( path.join( ROOT, PENDING ), 'utf8' ) ).routines;
	const base = mainPending();
	const bad = [];
	let indices = 0;
	let ones = 0;

	Object.keys( pending ).forEach( function each( r ) {
		const s = specs[ r ];
		pending[ r ].forEach( function eachP( name ) {
			const p = s && s.params.find( ( q ) => q.fortran === name );
			if ( !p || !p.index ) {
				bad.push( PENDING + ': ' + r + '.' + name + ' is not a scalar index in spec/' + r + '.json' );
			}
			if ( base && !( base[ r ] && base[ r ].includes( name ) ) ) {
				bad.push( PENDING + ': ' + r + '.' + name + ' is new; a new scalar index is 0-based (CONVENTIONS S12), never added to the pending list' );
			}
		});
	});
	Object.keys( specs ).sort().forEach( function each( r ) {
		specs[ r ].params.forEach( function eachP( p ) {
			if ( p.index ) {
				indices += 1;
				if ( p.base === 1 ) {
					ones += 1;
				}
				return;
			}
			if ( p.dtype === 'int32' && !p.dims && p.role !== 'info' && INDEXISH.test( p.reference || '' ) && !NOT_INDEX[ r + '.' + p.fortran ] ) {
				bad.push( 'spec/' + r + '.json: ' + p.fortran + ' reads like an index but is unclassified: add it to INDEX_SCALARS in bin/spec-gen/build.cjs, or to NOT_INDEX in bin/index-base.mjs with the reason' );
			}
		});
	});

	console.log( indices + ' scalar index arguments; ' + ( indices - ones ) + ' 0-based, ' + ones + ' still 1-based in ' + Object.keys( pending ).length + ' routines (ticket 0174)' + ( base ? '' : '; origin/main not available, growth not checked' ) );
	bad.forEach( function each( m ) {
		console.log( '  ' + m );
	});
	return ( check && bad.length ) ? 1 : 0;
}

process.exitCode = main();
