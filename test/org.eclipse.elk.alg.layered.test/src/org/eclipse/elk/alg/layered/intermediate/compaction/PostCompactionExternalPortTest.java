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
package org.eclipse.elk.alg.layered.intermediate.compaction;

import static org.junit.Assert.assertEquals;

import java.util.ArrayList;
import java.util.List;

import org.eclipse.elk.alg.layered.options.GraphCompactionStrategy;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.EdgeRouting;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkBendPoint;
import org.eclipse.elk.graph.ElkEdge;
import org.eclipse.elk.graph.ElkEdgeSection;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.ElkPort;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * Post-compaction of a graph whose compaction graph holds only external port dummies. A hierarchical node with one
 * port connected inside and one port without an edge gives the unconnected port's dummy a component of its own. The
 * minimum spacing over that component must not be infinite, or the enlarged and restored hitboxes become NaN and the
 * NaN spreads to the coordinates.
 */
public class PostCompactionExternalPortTest {

    @BeforeClass
    public static void init() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    /**
     * <pre>
     * node N78 {
     *     elk.layered.compaction.postCompaction.strategy: LEFT
     *     port P170
     *     port P173
     *     node N79 {
     *         port P178
     *     }
     *     edge N79.P178 -> P170
     * }
     * </pre>
     */
    @Test
    public void testOrthogonal() {
        ElkNode graph = graph();
        compound(graph, null);

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        assertNoNaN(graph);
    }

    /**
     * The graph of {@link #testOrthogonal()} with {@code elk.edgeRouting: SPLINES} on {@code N78} and a size for
     * {@code N79}: {@code node N79 { layout [ size: 20, 20 ] port P178 }}. Without a size, {@code N79} and the
     * external port dummy of {@code P170} get the same hitbox in the spline compaction graph, which the scanline
     * rejects for another reason.
     */
    @Test
    public void testSplines() {
        ElkNode graph = graph();
        compound(graph, EdgeRouting.SPLINES).getChildren().get(0).setDimensions(20, 20);

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        assertNoNaN(graph);
    }

    /**
     * The NaN reaches BK node placement in the parent graph, whose threshold strategy asserts non-negative space.
     *
     * <pre>
     * node N78 {
     *     elk.layered.compaction.postCompaction.strategy: LEFT
     *     port P169
     *     port P170
     *     port P171
     *     port P173
     *     node N79 {
     *         port P178
     *     }
     *     edge N79.P178 -> P170
     * }
     * node N169 {
     *     port P379
     *     port P380
     *     port P381
     * }
     * node N174 {
     *     port P402
     *     port P404
     *     port P405
     *     port P406
     *     node N176 {
     *         port P412
     *     }
     *     edge P402 -> N176.P412
     * }
     * edge N78.P170 -> N169.P379
     * edge N78.P171 -> N169.P381
     * edge N78.P173 -> N174.P404
     * edge N169.P380 -> N174.P406
     * edge N174.P405 -> N78.P169
     * </pre>
     */
    @Test
    public void testBkThresholdAssertion() {
        ElkNode graph = graph();

        ElkNode n78 = ElkGraphUtil.createNode(graph);
        n78.setProperty(LayeredOptions.COMPACTION_POST_COMPACTION_STRATEGY, GraphCompactionStrategy.LEFT);
        ElkPort p169 = ElkGraphUtil.createPort(n78);
        ElkPort p170 = ElkGraphUtil.createPort(n78);
        ElkPort p171 = ElkGraphUtil.createPort(n78);
        ElkPort p173 = ElkGraphUtil.createPort(n78);
        ElkNode n79 = ElkGraphUtil.createNode(n78);
        ElkGraphUtil.createSimpleEdge(ElkGraphUtil.createPort(n79), p170);

        ElkNode n169 = ElkGraphUtil.createNode(graph);
        ElkPort p379 = ElkGraphUtil.createPort(n169);
        ElkPort p380 = ElkGraphUtil.createPort(n169);
        ElkPort p381 = ElkGraphUtil.createPort(n169);

        ElkNode n174 = ElkGraphUtil.createNode(graph);
        ElkPort p402 = ElkGraphUtil.createPort(n174);
        ElkPort p404 = ElkGraphUtil.createPort(n174);
        ElkPort p405 = ElkGraphUtil.createPort(n174);
        ElkPort p406 = ElkGraphUtil.createPort(n174);
        ElkNode n176 = ElkGraphUtil.createNode(n174);
        ElkGraphUtil.createSimpleEdge(p402, ElkGraphUtil.createPort(n176));

        ElkGraphUtil.createSimpleEdge(p170, p379);
        ElkGraphUtil.createSimpleEdge(p171, p381);
        ElkGraphUtil.createSimpleEdge(p173, p404);
        ElkGraphUtil.createSimpleEdge(p380, p406);
        ElkGraphUtil.createSimpleEdge(p405, p169);

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        assertNoNaN(graph);
    }

    private static ElkNode graph() {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        return graph;
    }

    /** Adds {@code N78} of {@link #testOrthogonal()} to the graph. */
    private static ElkNode compound(final ElkNode graph, final EdgeRouting edgeRouting) {
        ElkNode n78 = ElkGraphUtil.createNode(graph);
        n78.setProperty(LayeredOptions.COMPACTION_POST_COMPACTION_STRATEGY, GraphCompactionStrategy.LEFT);
        if (edgeRouting != null) {
            n78.setProperty(CoreOptions.EDGE_ROUTING, edgeRouting);
        }
        ElkPort p170 = ElkGraphUtil.createPort(n78);
        ElkGraphUtil.createPort(n78); // P173, without an edge
        ElkNode n79 = ElkGraphUtil.createNode(n78);
        ElkGraphUtil.createSimpleEdge(ElkGraphUtil.createPort(n79), p170);
        return n78;
    }

    /** Asserts that no coordinate or size in the graph is NaN, listing the ones that are. */
    private static void assertNoNaN(final ElkNode graph) {
        List<String> nan = new ArrayList<>();
        collectNaN(graph, "root", nan);
        assertEquals("NaN coordinates", "[]", nan.toString());
    }

    private static void collectNaN(final ElkNode node, final String name, final List<String> nan) {
        check(nan, name + ".x", node.getX());
        check(nan, name + ".y", node.getY());
        check(nan, name + ".width", node.getWidth());
        check(nan, name + ".height", node.getHeight());
        for (int i = 0; i < node.getPorts().size(); i++) {
            ElkPort port = node.getPorts().get(i);
            check(nan, name + ".port" + i + ".x", port.getX());
            check(nan, name + ".port" + i + ".y", port.getY());
        }
        for (int i = 0; i < node.getContainedEdges().size(); i++) {
            ElkEdge edge = node.getContainedEdges().get(i);
            for (ElkEdgeSection section : edge.getSections()) {
                String edgeName = name + ".edge" + i;
                check(nan, edgeName + ".start", section.getStartX() + section.getStartY());
                check(nan, edgeName + ".end", section.getEndX() + section.getEndY());
                for (ElkBendPoint bend : section.getBendPoints()) {
                    check(nan, edgeName + ".bend", bend.getX() + bend.getY());
                }
            }
        }
        for (int i = 0; i < node.getChildren().size(); i++) {
            collectNaN(node.getChildren().get(i), name + ".child" + i, nan);
        }
    }

    private static void check(final List<String> nan, final String what, final double value) {
        if (Double.isNaN(value)) {
            nan.add(what);
        }
    }

}
