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
* Module-level Float64Array/Int32Array scratch (ticket 0171) is safe under the same import-graph condition and:
*
*   3. no function that uses such an array is on a call cycle within its module (directly or through the
*      module's other functions, nested ones included), so a recursive call cannot overwrite it while live;
*   4. a module that takes a callback (`@param {Function}`) has none, since user code could re-enter it;
*   5. no base.js function stores a parameter where it outlives the call: in a module-level binding, an
*      object property, or an object or array literal.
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

// 3-5. module-level real scratch
const REAL = /^const (\w+) = new (?:Float64|Int32)Array\( \d+ \);/gm;
const isFnNode = ( n ) => /^Function(Declaration|Expression)$|^ArrowFunctionExpression$/.test( n.type );
let realArrays = 0;
for ( const f of fs.globSync( 'lib/*/*/lib/base.js' ) ) {
	const src = fs.readFileSync( f, 'utf8' );
	const ast = parse( src, { 'ecmaVersion': 'latest', 'sourceType': 'module', 'locations': true } );
	const moduleBindings = new Set( ast.body.filter( ( b ) => b.type === 'VariableDeclaration' ).flatMap( ( b ) => b.declarations.map( ( d ) => d.id.name ) ) );
	// 5
	walk.fullAncestor( ast, ( fn, anc ) => {
		if ( fn.type !== 'FunctionDeclaration' ) return;
		// array parameters: indexed somewhere in the function (a scalar stored anywhere is a copy)
		const indexed = new Set(); walk.simple( fn.body, { MemberExpression( m ) { if ( m.computed && m.object.type === 'Identifier' ) indexed.add( m.object.name ); } } );
		const ps = new Set( fn.params.filter( ( p ) => p.type === 'Identifier' && indexed.has( p.name ) ).map( ( p ) => p.name ) );
		walk.fullAncestor( fn.body, ( id, a2 ) => {
			if ( id.type !== 'Identifier' || !ps.has( id.name ) ) return;
			const q = a2[ a2.length - 2 ];
			if ( a2.slice( 0, -1 ).some( ( x ) => isFnNode( x ) && x.params.some( ( p ) => p.type === 'Identifier' && p.name === id.name ) ) ) return; // a nested function's own parameter
			let how = null;
			if ( q.type === 'AssignmentExpression' && q.right === id && ( ( q.left.type === 'MemberExpression' && !q.left.computed ) || ( q.left.type === 'Identifier' && moduleBindings.has( q.left.name ) ) ) ) how = 'stored in ' + src.slice( q.left.start, q.left.end );
			else if ( q.type === 'Property' && q.value === id ) how = 'put in an object literal';
			else if ( q.type === 'ArrayExpression' ) how = 'put in an array literal';
			if ( how ) problems.push( `${f}:${id.loc.start.line}: parameter ${id.name} of ${fn.id.name} is ${how}` );
		} );
		void anc;
	} );
	const objs = new Set( [ ...src.matchAll( REAL ) ].map( ( m ) => m[ 1 ] ) );
	if ( !objs.size ) continue;
	realArrays += objs.size;
	// functions (module-level and nested declarations) and which of them use an array
	const fns = [];
	walk.full( ast, ( n ) => { if ( n.type === 'FunctionDeclaration' ) fns.push( n ); } );
	const names = new Set( fns.map( ( g ) => g.id.name ) );
	const calls = new Map( fns.map( ( g ) => [ g.id.name, new Set() ] ) );
	const uses = new Map( fns.map( ( g ) => [ g.id.name, new Set() ] ) );
	for ( const g of fns ) {
		walk.full( g.body, ( n ) => {
			if ( n.type === 'CallExpression' && n.callee.type === 'Identifier' && names.has( n.callee.name ) ) calls.get( g.id.name ).add( n.callee.name );
			if ( n.type === 'Identifier' && objs.has( n.name ) ) uses.get( g.id.name ).add( n.name );
		} );
	}
	const reaches = ( a, b, seen = new Set() ) => { for ( const x of calls.get( a ) || [] ) { if ( x === b ) return true; if ( !seen.has( x ) ) { seen.add( x ); if ( reaches( x, b, seen ) ) return true; } } return false; };
	// on a cycle, every array's uses must sit in one run of statements with no call back into the cycle
	const cycleCall = ( node, g ) => { let r = false; walk.full( node, ( n ) => { if ( n.type === 'CallExpression' && n.callee.type === 'Identifier' && names.has( n.callee.name ) && reaches( n.callee.name, g.id.name ) ) r = true; } ); return r; };
	const confined = ( g, x ) => {
		const refAnc = []; walk.fullAncestor( g.body, ( n, anc ) => { if ( n.type === 'Identifier' && n.name === x ) refAnc.push( anc.slice() ); } );
		let list = null;
		for ( let d = 0; ; d++ ) { const a = refAnc[ 0 ][ d ]; if ( !a || !refAnc.every( ( r ) => r[ d ] === a ) ) break; if ( a.type === 'BlockStatement' ) list = [ a.body, d ]; }
		if ( !list ) return false;
		const [ body, d ] = list;
		const idx = refAnc.map( ( r ) => body.indexOf( r[ d + 1 ] ) );
		return !body.slice( Math.min( ...idx ), Math.max( ...idx ) + 1 ).some( ( st ) => cycleCall( st, g ) );
	};
	for ( const g of fns ) if ( uses.get( g.id.name ).size && reaches( g.id.name, g.id.name ) && ![ ...uses.get( g.id.name ) ].every( ( x ) => confined( g, x ) ) ) problems.push( `${f}:${g.loc.start.line}: ${g.id.name} uses module-level scratch ${[ ...uses.get( g.id.name ) ].join( ', ' )} and is on a call cycle` );
	if ( /@param \{Function\}/.test( src ) && fns.some( ( g ) => uses.get( g.id.name ).size ) ) problems.push( `${f}: takes a callback and uses module-level scratch ${[ ...objs ].join( ', ' )}` );
}

console.log( `modules ${graph.size}, import edges ${[ ...graph.values() ].reduce( ( s, x ) => s + x.size, 0 )}, Complex128 parameters ${params}, module-level real scratch arrays ${realArrays}` );
if ( problems.length ) {
	problems.forEach( ( p ) => console.log( '  ' + p ) );
	console.log( `${problems.length} problem(s)` );
	process.exit( 1 );
}
console.log( 'ok' );
