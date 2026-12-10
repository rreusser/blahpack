#!/usr/bin/env node
/**
* Checks what makes module-level complex scalars and scratch safe (CONVENTIONS X11, ticket 0170).
*
* base.js functions pass complex scalars as module-level `{ re, im }` objects set just before the
* call, and keep small Complex128Array scratch at module level. That is safe when:
*
*   1. no call re-enters a module while one of its objects holds a value: the import graph of lib/
*      modules has no cycle, and in a module that calls its own routine no such object is passed to
*      that routine, and no recursive call comes between setting an object and the call that reads it;
*   2. every base.js routine that takes a `{Complex128}` parameter only reads its `.re`/`.im` (or
*      `real()`/`imag()`), or passes it on, so no callee keeps the object past the call.
*
* Usage: node bin/check-complex-scalars.mjs
* Exit status 1 when a condition fails.
*/

import fs from 'node:fs';
import path from 'node:path';
import { parse } from 'acorn';
import * as walk from 'acorn-walk';

const files = fs.globSync( 'lib/*/*/lib/*.js' );
const modOf = ( f ) => { const m = f.match( /^lib\/(?:blas|lapack|arpack)\/([^/]+)\/lib\// ); return m ? m[ 1 ] : null; };
const problems = [];

// 1a. import graph
const graph = new Map();
for ( const f of files ) {
	const a = modOf( f );
	if ( !graph.has( a ) ) graph.set( a, new Set() );
	for ( const m of fs.readFileSync( f, 'utf8' ).matchAll( /from '(\.[^']+)'/g ) ) {
		const b = modOf( path.join( path.dirname( f ), m[ 1 ] ) );
		if ( b && b !== a ) graph.get( a ).add( b );
	}
}
const state = new Map();
const stack = [];
function dfs( v ) {
	state.set( v, 1 );
	stack.push( v );
	for ( const w of graph.get( v ) || [] ) {
		if ( state.get( w ) === 1 ) problems.push( 'import cycle: ' + stack.slice( stack.indexOf( w ) ).concat( w ).join( ' -> ' ) );
		else if ( !state.get( w ) ) dfs( w );
	}
	stack.pop();
	state.set( v, 2 );
}
for ( const v of graph.keys() ) if ( !state.get( v ) ) dfs( v );

/**
* In a module that calls its own routine, reports an object passed to that routine, or set and then
* read by a call with a recursive call in between (within one statement list).
*/
function checkReentry( f, ast, routine, objs ) {
	const isSelf = ( n ) => n.type === 'CallExpression' && n.callee.type === 'Identifier' && n.callee.name === routine;
	let self = false;
	walk.simple( ast, { CallExpression( n ) { if ( isSelf( n ) ) self = true; } } );
	if ( !self ) return;
	const visit = ( stmts ) => {
		const live = new Set();
		for ( const st of stmts ) {
			let sets = [], reads = [], recursive = false;
			walk.full( st, ( n ) => {
				if ( isSelf( n ) ) {
					recursive = true;
					n.arguments.forEach( ( a ) => { if ( a.type === 'Identifier' && objs.has( a.name ) ) problems.push( `${f}:${n.loc.start.line}: ${a.name} is passed to ${routine} itself` ); } );
				}
				if ( n.type === 'AssignmentExpression' && n.left.type === 'MemberExpression' && n.left.object.type === 'Identifier' && objs.has( n.left.object.name ) ) sets.push( n.left.object.name );
				if ( n.type === 'CallExpression' ) n.arguments.forEach( ( a ) => { if ( a.type === 'Identifier' && objs.has( a.name ) ) reads.push( a.name ); } );
			} );
			if ( recursive && live.size ) problems.push( `${f}:${st.loc.start.line}: ${routine} recurses while ${[ ...live ].join( ', ' )} holds a value set for a later call` );
			sets.forEach( ( x ) => live.add( x ) );
			reads.forEach( ( x ) => live.delete( x ) );
		}
	};
	walk.full( ast, ( n ) => { if ( n.type === 'BlockStatement' || n.type === 'Program' ) visit( n.body ); else if ( n.type === 'SwitchCase' ) visit( n.consequent ); } );
}

// 1b. self-recursive modules with module-level mutable complex objects; 2. callee contract
const MUTABLE = /^const (\w+) = (?:\{ 're': [^}]*\}|new Complex128Array\( \d \));/gm;
let params = 0;
for ( const f of fs.globSync( 'lib/*/*/lib/base.js' ) ) {
	const src = fs.readFileSync( f, 'utf8' );
	const routine = modOf( f );
	const ast = parse( src, { 'ecmaVersion': 'latest', 'sourceType': 'module', 'locations': true } );
	const fns = ast.body.filter( ( n ) => n.type === 'FunctionDeclaration' );
	const main = fns.find( ( n ) => n.id.name === routine );
	const objs = new Set( [ ...src.matchAll( MUTABLE ) ].map( ( m ) => m[ 1 ] ) );
	if ( objs.size ) checkReentry( f, ast, routine, objs );
	if ( !main ) continue;
	const doc = src.slice( 0, main.start ).split( '/**' ).pop();
	for ( const [ , p ] of doc.matchAll( /@param \{Complex128\} (\w+)/g ) ) {
		params++;
		walk.fullAncestor( main.body, ( node, anc ) => {
			if ( node.type !== 'Identifier' || node.name !== p ) return;
			const par = anc[ anc.length - 2 ];
			if ( par.type === 'MemberExpression' && par.object === node && !par.computed && /^(re|im)$/.test( par.property.name ) && !( anc[ anc.length - 3 ].type === 'AssignmentExpression' && anc[ anc.length - 3 ].left === par ) ) return;
			if ( par.type === 'MemberExpression' && par.object === node && par.computed && par.property.type === 'Literal' && !( anc[ anc.length - 3 ].type === 'AssignmentExpression' && anc[ anc.length - 3 ].left === par ) ) return; // zrot's Float64Array pair (ticket 0085)
			if ( par.type === 'CallExpression' && par.arguments.includes( node ) ) return; // read, or passed on: the callee is checked too
			problems.push( `${f}:${node.loc.start.line}: Complex128 parameter ${p} is used other than by reading .re/.im (${par.type})` );
		} );
	}
}

console.log( `modules ${graph.size}, import edges ${[ ...graph.values() ].reduce( ( s, x ) => s + x.size, 0 )}, Complex128 parameters ${params}` );
if ( problems.length ) {
	problems.forEach( ( p ) => console.log( '  ' + p ) );
	console.log( `${problems.length} problem(s)` );
	process.exit( 1 );
}
console.log( 'ok' );
