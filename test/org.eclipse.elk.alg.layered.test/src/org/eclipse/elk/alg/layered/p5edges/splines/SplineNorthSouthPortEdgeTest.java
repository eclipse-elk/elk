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
package org.eclipse.elk.alg.layered.p5edges.splines;

import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import org.eclipse.elk.alg.layered.graph.LEdge;
import org.eclipse.elk.alg.layered.graph.LGraph;
import org.eclipse.elk.alg.layered.graph.LNode;
import org.eclipse.elk.alg.layered.graph.Layer;
import org.eclipse.elk.alg.layered.intermediate.FinalSplineBendpointsCalculator;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.test.framework.LayoutTestRunner;
import org.eclipse.elk.alg.test.framework.annotations.Algorithm;
import org.eclipse.elk.alg.test.framework.annotations.DefaultConfiguration;
import org.eclipse.elk.alg.test.framework.annotations.GraphProvider;
import org.eclipse.elk.alg.test.framework.annotations.TestAfterProcessor;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.Direction;
import org.eclipse.elk.core.options.EdgeRouting;
import org.eclipse.elk.core.options.PortConstraints;
import org.eclipse.elk.core.options.PortSide;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.ElkPort;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.runner.RunWith;

/**
 * Tests that edges leaving a north or south port are routed as splines with bend points, instead of being drawn as
 * straight lines.
 */
@RunWith(LayoutTestRunner.class)
@Algorithm(LayeredOptions.ALGORITHM_ID)
@DefaultConfiguration()
public class SplineNorthSouthPortEdgeTest {

    @GraphProvider
    public ElkNode produceGraph() {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.DIRECTION, Direction.RIGHT);
        graph.setProperty(LayeredOptions.EDGE_ROUTING, EdgeRouting.SPLINES);

        ElkNode n1 = node(graph);
        ElkNode n2 = node(graph);
        ElkGraphUtil.createSimpleEdge(port(n1, PortSide.NORTH), port(n2, PortSide.NORTH));

        ElkNode n3 = node(graph);
        ElkNode n4 = node(graph);
        ElkGraphUtil.createSimpleEdge(port(n3, PortSide.SOUTH), port(n4, PortSide.WEST));

        ElkNode n5 = node(graph);
        ElkNode n6 = node(graph);
        ElkNode n7 = node(graph);
        ElkPort hyperSource = port(n5, PortSide.NORTH);
        ElkGraphUtil.createSimpleEdge(hyperSource, port(n6, PortSide.WEST));
        ElkGraphUtil.createSimpleEdge(hyperSource, port(n7, PortSide.WEST));

        return graph;
    }

    private static ElkNode node(final ElkNode graph) {
        ElkNode node = ElkGraphUtil.createNode(graph);
        node.setDimensions(30, 30);
        node.setProperty(CoreOptions.PORT_CONSTRAINTS, PortConstraints.FIXED_SIDE);
        return node;
    }

    private static ElkPort port(final ElkNode node, final PortSide side) {
        ElkPort port = ElkGraphUtil.createPort(node);
        port.setProperty(CoreOptions.PORT_SIDE, side);
        port.setDimensions(0, 1);
        return port;
    }

    @TestAfterProcessor(FinalSplineBendpointsCalculator.class)
    public void testEdgesLeavingNorthSouthPortsHaveControlPoints(final Object graph) {
        int count = 0;
        for (Layer layer : ((LGraph) graph).getLayers()) {
            for (LNode node : layer.getNodes()) {
                for (LEdge edge : node.getOutgoingEdges()) {
                    PortSide side = edge.getSource().getSide();
                    if (side != PortSide.NORTH && side != PortSide.SOUTH) {
                        continue;
                    }
                    count++;
                    assertFalse("edge " + edge + " has no spline control points", edge.getBendPoints().isEmpty());
                }
            }
        }
        assertTrue("no edges leave north or south ports", count > 0);
    }
}
