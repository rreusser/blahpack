#!/usr/bin/env node

/**
* Generator: data/fortran-sign-calls.json, the number of `SIGN( A, B )` and
* `DSIGN( A, B )` calls in each reference routine's executable code (ticket 0153).
*
* Rule blahpack/fortran-sign-copysign reads it: a module's base.js must call
* `copysign` (lib/util.js, gfortran's SIGN bit for bit) at least that many
* times. The reference sources are not in the repository, so the rule reads
* this committed file and not the sources. Developer-time only: needs the
* Fortran sources (bin/fetch-reference.sh).
*
*   node bin/gen-fortran-sign-calls.mjs           regenerate the file
*   node bin/gen-fortran-sign-calls.mjs --check   exit 1 if it is out of date
*/

import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';

const require = createRequire( import.meta.url );
const REF = require( './lib/reference.cjs' );
const ROOT = path.resolve( path.dirname( new URL( import.meta.url ).pathname ), '..' );
const OUT = path.join( ROOT, 'data', 'fortran-sign-calls.json' );

// A call of the intrinsic: not part of a longer name (THSIGN, ISIGN, DSIGN's own D aside).
const CALL = /(?<![A-Za-z0-9_%])D?SIGN\s*\(/gi;

function count( file ) {
	const free = /\.f90$/i.test( file );
	let n = 0;
	for ( const raw of fs.readFileSync( file, 'utf8' ).split( '\n' ) ) {
		if ( ( !free && /^[*cC!]/.test( raw ) ) || /^\s*!/.test( raw ) ) {
			continue;
		}
		const line = raw.replace( /!.*$/, '' );
		n += ( line.match( CALL ) || [] ).length;
	}
	return n;
}

function generate() {
	const out = {};
	for ( const dir of [ REF.SRC, REF.BLAS ] ) {
		for ( const f of fs.readdirSync( dir ).filter( ( x ) => /\.(f|f90)$/i.test( x ) ) ) {
			const n = count( path.join( dir, f ) );
			if ( n > 0 ) {
				out[ f.replace( /\.(f|f90)$/i, '' ).toLowerCase() ] = n;
			}
		}
	}
	const sorted = {};
	Object.keys( out ).sort().forEach( ( k ) => {
		sorted[ k ] = out[ k ];
	});
	return JSON.stringify( sorted, null, '\t' ) + '\n';
}

function main( argv ) {
	if ( !fs.existsSync( REF.SRC ) ) {
		console.error( 'gen-fortran-sign-calls: needs the Fortran sources (bin/fetch-reference.sh)' );
		process.exitCode = 2;
		return;
	}
	const text = generate();
	if ( argv.includes( '--check' ) ) {
		const ok = fs.existsSync( OUT ) && fs.readFileSync( OUT, 'utf8' ) === text;
		console.log( 'gen-fortran-sign-calls: ' + ( ok ? 'data/fortran-sign-calls.json is up to date' : 'data/fortran-sign-calls.json is out of date; run node bin/gen-fortran-sign-calls.mjs' ) );
		process.exitCode = ok ? 0 : 1;
		return;
	}
	fs.writeFileSync( OUT, text );
	console.log( 'gen-fortran-sign-calls: wrote ' + path.relative( ROOT, OUT ) + ' (' + Object.keys( JSON.parse( text ) ).length + ' routines)' );
}

main( process.argv.slice( 2 ) );
