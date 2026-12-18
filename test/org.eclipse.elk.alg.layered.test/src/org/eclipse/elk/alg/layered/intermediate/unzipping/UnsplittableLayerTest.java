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
package org.eclipse.elk.alg.layered.intermediate.unzipping;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.awt.geom.Line2D;
import java.awt.geom.Rectangle2D;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.List;

import org.eclipse.elk.alg.layered.options.LayerUnzippingStrategy;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.layered.options.WrappingStrategy;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.math.KVector;
import org.eclipse.elk.core.math.KVectorChain;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.EdgeRouting;
import org.eclipse.elk.core.options.PortConstraints;
import org.eclipse.elk.core.options.PortSide;
import org.eclipse.elk.core.util.ElkUtil;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkEdge;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.ElkPort;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/**
 * The unzipper must leave a layer whole if some of its nodes belong together: two nodes joined by an in-layer edge, or
 * a north/south port dummy and the node of its port.
 */
@RunWith(Parameterized.class)
public class UnsplittableLayerTest {

    @Parameters(name = "{0}")
    public static Collection<Object[]> routings() {
        return Arrays.asList(new Object[][] { { EdgeRouting.ORTHOGONAL }, { EdgeRouting.POLYLINE },
                { EdgeRouting.SPLINES } });
    }

    private static final double SIZE = 30;
    private static final double TOLERANCE = 1e-9;

    private final EdgeRouting routing;

    @BeforeClass
    public static void init() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    public UnsplittableLayerTest(final EdgeRouting routing) {
        this.routing = routing;
    }

    /**
     * An edge that leaves {@code W} on the west side. The dummy of the inverted port is joined to {@code W} by an
     * in-layer edge.
     *
     * <pre>
     * elk.layered.layerUnzipping.strategy: ALTERNATING
     * node W {
     *     portConstraints: FIXED_SIDE
     *     port p { ^port.side: WEST }
     *     port q
     * }
     * node T
     * edge W.p -> T
     * </pre>
     */
    @Test
    public void testInvertedOutput() {
        ElkNode graph = graph();
        ElkNode w = node(graph);
        ElkNode t = node(graph);
        ElkPort p = port(w, PortSide.WEST);
        ElkGraphUtil.createPort(w);
        ElkEdge edge = ElkGraphUtil.createSimpleEdge(p, t);

        layout(graph);

        assertTrue("T is right of W", t.getX() > w.getX() + SIZE);
        assertAvoids(edge, w);
    }

    /** The graph of {@link #testInvertedOutput()} with the edge {@code T -> W.p} and {@code p} on the east side. */
    @Test
    public void testInvertedInput() {
        ElkNode graph = graph();
        ElkNode w = node(graph);
        ElkNode t = node(graph);
        ElkPort p = port(w, PortSide.EAST);
        ElkGraphUtil.createPort(w);
        ElkEdge edge = ElkGraphUtil.createSimpleEdge(t, p);

        layout(graph);

        assertTrue("W is right of T", w.getX() > t.getX() + SIZE);
        assertAvoids(edge, w);
    }

    /**
     * Two inverted ports on {@code W}, whose split layer made the node placer fail with every edge router.
     *
     * <pre>
     * elk.layered.layerUnzipping.strategy: ALTERNATING
     * node V
     * node W {
     *     portConstraints: FIXED_SIDE
     *     port a { ^port.side: WEST }
     *     port b { ^port.side: WEST }
     *     port c
     * }
     * node T { port t }
     * edge W.a -> T.t
     * edge V -> T.t
     * edge W.b -> T
     * </pre>
     */
    @Test
    public void testTwoInvertedOutputs() {
        ElkNode graph = graph();
        ElkNode v = node(graph);
        ElkNode w = node(graph);
        ElkNode t = node(graph);
        ElkPort a = port(w, PortSide.WEST);
        ElkPort b = port(w, PortSide.WEST);
        ElkGraphUtil.createPort(w);
        ElkPort tPort = ElkGraphUtil.createPort(t);
        ElkEdge edge1 = ElkGraphUtil.createSimpleEdge(a, tPort);
        ElkGraphUtil.createSimpleEdge(v, tPort);
        ElkEdge edge2 = ElkGraphUtil.createSimpleEdge(b, t);

        layout(graph);

        assertEquals("V and W stay in one layer", v.getX(), w.getX(), TOLERANCE);
        assertAvoids(edge1, w);
        assertAvoids(edge2, w);
    }

    /** {@code MULTI_EDGE} wrapping runs before the unzipper and joins dummies of one layer. */
    @Test
    public void testMultiEdgeWrapping() {
        ElkNode graph = graph();
        graph.setProperty(LayeredOptions.WRAPPING_STRATEGY, WrappingStrategy.MULTI_EDGE);
        ElkNode[] chain = new ElkNode[8];
        for (int i = 0; i < chain.length; i++) {
            chain[i] = node(graph);
            if (i > 0) {
                ElkGraphUtil.createSimpleEdge(chain[i - 1], chain[i]);
            }
        }

        layout(graph);

        assertTrue("the last node is in a lower row than the first",
                chain[chain.length - 1].getY() >= chain[0].getY() + SIZE);
    }

    /**
     * The dummy of the north port has to stay in the layer of {@code W}.
     *
     * <pre>
     * elk.layered.layerUnzipping.strategy: ALTERNATING
     * node W {
     *     portConstraints: FIXED_SIDE
     *     port p { ^port.side: NORTH }
     * }
     * node T
     * edge T -> W.p
     * </pre>
     */
    @Test
    public void testNorthPortInput() {
        ElkNode graph = graph();
        ElkNode w = node(graph);
        ElkNode t = node(graph);
        ElkEdge edge = ElkGraphUtil.createSimpleEdge(t, port(w, PortSide.NORTH));

        layout(graph);

        assertTrue("W is right of T", w.getX() > t.getX() + SIZE);
        assertAvoids(edge, w);
    }

    /** The graph of {@link #testNorthPortInput()} with the edge {@code W.p -> T} and {@code p} on the south side. */
    @Test
    public void testSouthPortOutput() {
        ElkNode graph = graph();
        ElkNode w = node(graph);
        ElkNode t = node(graph);
        ElkEdge edge = ElkGraphUtil.createSimpleEdge(port(w, PortSide.SOUTH), t);

        layout(graph);

        assertTrue("T is right of W", t.getX() > w.getX() + SIZE);
        assertAvoids(edge, w);
    }

    /**
     * Only the layer of {@code V} and {@code W} has an in-layer edge, so the layer of the four targets is still split.
     *
     * <pre>
     * elk.layered.layerUnzipping.strategy: ALTERNATING
     * node V
     * node W {
     *     portConstraints: FIXED_SIDE
     *     port p { ^port.side: WEST }
     *     port q
     * }
     * node T0
     * node T1
     * node T2
     * node T3
     * edge W.p -> T0
     * edge V -> T0
     * edge V -> T1
     * edge V -> T2
     * edge V -> T3
     * </pre>
     */
    @Test
    public void testOtherLayerIsStillSplit() {
        ElkNode graph = graph();
        ElkNode v = node(graph);
        ElkNode w = node(graph);
        ElkPort p = port(w, PortSide.WEST);
        ElkGraphUtil.createPort(w);
        ElkNode[] targets = new ElkNode[4];
        for (int i = 0; i < targets.length; i++) {
            targets[i] = node(graph);
        }
        ElkEdge edge = ElkGraphUtil.createSimpleEdge(p, targets[0]);
        for (ElkNode target : targets) {
            ElkGraphUtil.createSimpleEdge(v, target);
        }

        layout(graph);

        assertEquals("V and W stay in one layer", v.getX(), w.getX(), TOLERANCE);
        double[] x = Arrays.stream(targets).mapToDouble(ElkNode::getX).sorted().toArray();
        assertTrue("the targets are right of V and W", x[0] > w.getX() + SIZE);
        assertEquals("two targets share the first sub-layer", x[0], x[1], TOLERANCE);
        assertTrue("the second sub-layer is right of the first", x[2] > x[1] + SIZE);
        assertEquals("two targets share the second sub-layer", x[2], x[3], TOLERANCE);
        assertAvoids(edge, w);
    }

    private void layout(final ElkNode graph) {
        graph.setProperty(CoreOptions.EDGE_ROUTING, routing);
        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());
    }

    /**
     * Asserts that the edge does not run through the node. Splines are skipped: their bend points are control points,
     * and the line between them is not the curve.
     */
    private void assertAvoids(final ElkEdge edge, final ElkNode node) {
        KVectorChain points = ElkUtil.createVectorChain(edge.getSections().get(0));
        if (routing == EdgeRouting.SPLINES) {
            return;
        }
        Rectangle2D interior = new Rectangle2D.Double(node.getX() + 1, node.getY() + 1, SIZE - 2, SIZE - 2);
        List<String> crossing = new ArrayList<>();
        for (int i = 1; i < points.size(); i++) {
            KVector from = points.get(i - 1);
            KVector to = points.get(i);
            if (interior.intersectsLine(new Line2D.Double(from.x, from.y, to.x, to.y))) {
                crossing.add(from + " to " + to);
            }
        }
        assertEquals("segments through the node", "[]", crossing.toString());
    }

    private static ElkNode graph() {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        graph.setProperty(LayeredOptions.LAYER_UNZIPPING_STRATEGY, LayerUnzippingStrategy.ALTERNATING);
        return graph;
    }

    private static ElkNode node(final ElkNode parent) {
        ElkNode node = ElkGraphUtil.createNode(parent);
        node.setDimensions(SIZE, SIZE);
        return node;
    }

    private static ElkPort port(final ElkNode node, final PortSide side) {
        node.setProperty(CoreOptions.PORT_CONSTRAINTS, PortConstraints.FIXED_SIDE);
        ElkPort port = ElkGraphUtil.createPort(node);
        port.setProperty(CoreOptions.PORT_SIDE, side);
        return port;
    }

}
