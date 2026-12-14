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
package org.eclipse.elk.alg.layered.intermediate.wrapping;

import static org.junit.Assert.assertTrue;

import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.layered.options.WrappingStrategy;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.PortConstraints;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.ElkPort;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * {@code MULTI_EDGE} wrapping must not leave an empty layer behind. Shortening a wrapped edge moves its breaking point
 * into another layer, and the crossing minimization of the next layout phase cannot handle the layer it leaves if
 * nothing else is in there.
 */
public class MultiEdgeWrappingEmptyLayerTest {

    @BeforeClass
    public static void init() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    /**
     * The edge {@code p1 -> n3} is wrapped, so {@code n2} and {@code n3} form the second row.
     *
     * <pre>
     * node n1 {
     *     elk.layered.wrapping.strategy: MULTI_EDGE
     *     port p1
     *     node n2 { layout [ size: 100, 40 ] }
     *     node n3
     *     edge n2 -> n3
     *     edge p1 -> n3
     * }
     * </pre>
     */
    @Test
    public void testExternalPort() {
        ElkNode graph = graph();
        ElkNode n1 = ElkGraphUtil.createNode(graph);
        n1.setProperty(LayeredOptions.WRAPPING_STRATEGY, WrappingStrategy.MULTI_EDGE);
        ElkPort p1 = ElkGraphUtil.createPort(n1);
        ElkNode n2 = node(n1, 100, 40);
        ElkNode n3 = node(n1, 0, 0);
        ElkGraphUtil.createSimpleEdge(n2, n3);
        ElkGraphUtil.createSimpleEdge(p1, n3);

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        assertTrue("n2 is left of n3", n2.getX() + n2.getWidth() < n3.getX());
        assertTrue("n2 and n3 are below the port", p1.getY() < Math.min(n2.getY(), n3.getY()));
    }

    /**
     * The edge {@code n1.p1 -> n3} is wrapped, so {@code n3} forms the second row.
     *
     * <pre>
     * elk.layered.wrapping.strategy: MULTI_EDGE
     * node n1 {
     *     layout [ size: 20, 20 ]
     *     elk.portConstraints: FIXED_ORDER
     *     port p1
     * }
     * node n2 { layout [ size: 69, 41 ] }
     * node n3 { layout [ size: 30, 30 ] }
     * edge n1.p1 -> n3
     * edge n2 -> n1
     * </pre>
     */
    @Test
    public void testFlatGraph() {
        ElkNode graph = graph();
        graph.setProperty(LayeredOptions.WRAPPING_STRATEGY, WrappingStrategy.MULTI_EDGE);
        ElkNode n1 = node(graph, 20, 20);
        n1.setProperty(CoreOptions.PORT_CONSTRAINTS, PortConstraints.FIXED_ORDER);
        ElkPort p1 = ElkGraphUtil.createPort(n1);
        ElkNode n2 = node(graph, 69, 41);
        ElkNode n3 = node(graph, 30, 30);
        ElkGraphUtil.createSimpleEdge(p1, n3);
        ElkGraphUtil.createSimpleEdge(n2, n1);

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        assertTrue("n2 is left of n1", n2.getX() + n2.getWidth() < n1.getX());
        assertTrue("n3 is below n1 and n2", n3.getY() > Math.max(n1.getY() + n1.getHeight(),
                n2.getY() + n2.getHeight()));
        assertTrue("n3 starts at the left again", n3.getX() < n1.getX());
    }

    private static ElkNode graph() {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        return graph;
    }

    private static ElkNode node(final ElkNode parent, final double width, final double height) {
        ElkNode node = ElkGraphUtil.createNode(parent);
        node.setDimensions(width, height);
        return node;
    }

}
