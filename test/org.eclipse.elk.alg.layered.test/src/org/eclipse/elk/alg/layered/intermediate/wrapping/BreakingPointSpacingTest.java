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

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import org.eclipse.elk.alg.layered.graph.LGraph;
import org.eclipse.elk.alg.layered.graph.LNode.NodeType;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.layered.options.NodePlacementStrategy;
import org.eclipse.elk.alg.layered.options.Spacings;
import org.eclipse.elk.alg.layered.options.WrappingStrategy;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.PortConstraints;
import org.eclipse.elk.core.options.PortSide;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.ElkPort;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * {@code MULTI_EDGE} wrapping can put a breaking point into the layer of a north/south port dummy or of an external
 * port dummy, so the node placers need a vertical spacing for these pairs.
 */
public class BreakingPointSpacingTest {

    private static final double TOLERANCE = 1e-9;
    private static final double EDGE_NODE_SPACING = 7;

    @BeforeClass
    public static void init() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    @Test
    public void testVerticalSpacing() {
        LGraph graph = new LGraph();
        graph.setProperty(LayeredOptions.SPACING_EDGE_NODE, EDGE_NODE_SPACING);
        Spacings spacings = new Spacings(graph);

        for (NodeType type : new NodeType[] { NodeType.NORTH_SOUTH_PORT, NodeType.EXTERNAL_PORT }) {
            assertEquals(type + " below a breaking point", EDGE_NODE_SPACING,
                    spacings.getVerticalSpacing(NodeType.BREAKING_POINT, type), TOLERANCE);
            assertEquals(type + " above a breaking point", EDGE_NODE_SPACING,
                    spacings.getVerticalSpacing(type, NodeType.BREAKING_POINT), TOLERANCE);
        }
    }

    /**
     * {@code n2} forms the second row. Every node placer asks for the spacing.
     *
     * <pre>
     * elk.layered.wrapping.strategy: MULTI_EDGE
     * node n1
     * node n2
     * node n3 {
     *     layout [ size: 40, 20 ]
     *     elk.portConstraints: FIXED_SIDE
     *     port p1 { elk.^port.side: SOUTH }
     * }
     * edge n1 -> n2
     * edge n1 -> n3
     * edge n3.p1 -> n2
     * </pre>
     */
    @Test
    public void testNorthSouthPort() {
        for (NodePlacementStrategy placement : PLACEMENTS) {
            ElkNode graph = graph();
            graph.setProperty(LayeredOptions.WRAPPING_STRATEGY, WrappingStrategy.MULTI_EDGE);
            graph.setProperty(LayeredOptions.NODE_PLACEMENT_STRATEGY, placement);
            ElkNode n1 = node(graph, 0, 0);
            ElkNode n2 = node(graph, 0, 0);
            ElkNode n3 = node(graph, 40, 20);
            ElkPort p1 = port(n3, PortSide.SOUTH);
            ElkGraphUtil.createSimpleEdge(n1, n2);
            ElkGraphUtil.createSimpleEdge(n1, n3);
            ElkGraphUtil.createSimpleEdge(p1, n2);

            new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

            assertBelow(placement, n3, n2);
        }
    }

    /**
     * The edge {@code n2 -> n3} is wrapped, so {@code n3} and {@code n4} form the second row.
     *
     * <pre>
     * node n1 {
     *     elk.layered.wrapping.strategy: MULTI_EDGE
     *     elk.portConstraints: FIXED_SIDE
     *     port p1 { elk.^port.side: NORTH }
     *     node n2 { layout [ size: 10, 10 ] }
     *     node n3 { layout [ size: 100, 40 ] }
     *     node n4
     *     edge n2 -> n3
     *     edge n3 -> n4
     *     edge n3 -> p1
     * }
     * </pre>
     */
    @Test
    public void testExternalPort() {
        for (NodePlacementStrategy placement : PLACEMENTS) {
            ElkNode graph = graph();
            ElkNode n1 = ElkGraphUtil.createNode(graph);
            n1.setProperty(LayeredOptions.WRAPPING_STRATEGY, WrappingStrategy.MULTI_EDGE);
            n1.setProperty(LayeredOptions.NODE_PLACEMENT_STRATEGY, placement);
            ElkPort p1 = port(n1, PortSide.NORTH);
            ElkNode n2 = node(n1, 10, 10);
            ElkNode n3 = node(n1, 100, 40);
            ElkNode n4 = node(n1, 0, 0);
            ElkGraphUtil.createSimpleEdge(n2, n3);
            ElkGraphUtil.createSimpleEdge(n3, n4);
            ElkGraphUtil.createSimpleEdge(n3, p1);

            new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

            assertBelow(placement, n2, n3);
            assertTrue(placement + ": n4 is right of n3", n3.getX() + n3.getWidth() < n4.getX());
        }
    }

    private static final NodePlacementStrategy[] PLACEMENTS = { NodePlacementStrategy.BRANDES_KOEPF,
        NodePlacementStrategy.NETWORK_SIMPLEX, NodePlacementStrategy.LINEAR_SEGMENTS, NodePlacementStrategy.SIMPLE };

    /** Asserts that the lower node, which starts a new row, lies below the upper one. */
    private static void assertBelow(final NodePlacementStrategy placement, final ElkNode upper, final ElkNode lower) {
        assertTrue(placement + ": node at y " + lower.getY() + " lies below the one that ends at "
                + (upper.getY() + upper.getHeight()), lower.getY() >= upper.getY() + upper.getHeight());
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

    private static ElkPort port(final ElkNode node, final PortSide side) {
        node.setProperty(CoreOptions.PORT_CONSTRAINTS, PortConstraints.FIXED_SIDE);
        ElkPort port = ElkGraphUtil.createPort(node);
        port.setProperty(CoreOptions.PORT_SIDE, side);
        return port;
    }

}
