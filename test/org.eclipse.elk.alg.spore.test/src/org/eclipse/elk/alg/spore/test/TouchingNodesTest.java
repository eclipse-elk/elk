/*******************************************************************************
 * Copyright (c) 2026 Kiel University and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.

 * This Source Code may also be made available under the following Secondary
 * Licenses when the conditions for such availability set forth in the Eclipse
 * Public License v. 2.0 are satisfied: GPL-3.0 which is available at
 * https://www.gnu.org/licenses/gpl-3.0-standalone.html.
 *
 * SPDX-License-Identifier: EPL-2.0 OR GPL-3.0-or-later
 *******************************************************************************/
package org.eclipse.elk.alg.spore.test;

import static org.junit.Assert.assertEquals;

import org.eclipse.elk.alg.spore.options.SporeMetaDataProvider;
import org.eclipse.elk.alg.spore.options.SporeOverlapRemovalOptions;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.data.LayoutMetaDataService;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.util.BasicProgressMonitor;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * Overlap removal with the default {@code INVERTED_OVERLAP} cost function, whose cost of a pair of nodes that touch on
 * one axis and are apart on the other is the gap between them. {@code ElkMath.shortestDistance} returned a negative
 * distance for such pairs, which gave them an overlap cost instead.
 */
public class TouchingNodesTest {

	private static final double TOLERANCE = 0.01;

	@BeforeClass
	public static void registerSpore() {
		LayoutMetaDataService.getInstance().registerLayoutMetaDataProviders(new SporeMetaDataProvider());
	}

	/**
	 * <pre>
	 * algorithm: sporeOverlap
	 * node a { layout [ position: 60, 10 size: 10, 30 ] }
	 * node b { layout [ position: 40, 30 size: 20, 10 ] }
	 * node c { layout [ position: 30, 20 size: 30, 40 ] }
	 * </pre>
	 */
	@Test
	public void testThreeNodes() {
		ElkNode graph = ElkGraphUtil.createGraph();
		graph.setProperty(CoreOptions.ALGORITHM, SporeOverlapRemovalOptions.ALGORITHM_ID);
		ElkNode a = node(graph, 60, 10, 10, 30);
		ElkNode b = node(graph, 40, 30, 20, 10);
		ElkNode c = node(graph, 30, 20, 30, 40);

		new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());

		assertEquals(46, a.getX(), TOLERANCE);
		assertEquals(26, a.getY(), TOLERANCE);
		assertEquals(52.67, b.getX(), TOLERANCE);
		assertEquals(8, b.getY(), TOLERANCE);
		assertEquals(8, c.getX(), TOLERANCE);
		assertEquals(42, c.getY(), TOLERANCE);
	}

	private static ElkNode node(final ElkNode graph, final double x, final double y, final double width,
			final double height) {
		ElkNode node = ElkGraphUtil.createNode(graph);
		node.setLocation(x, y);
		node.setDimensions(width, height);
		return node;
	}

}
