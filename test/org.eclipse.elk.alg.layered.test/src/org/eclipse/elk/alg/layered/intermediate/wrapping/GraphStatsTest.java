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

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.List;

import org.eclipse.elk.alg.layered.graph.LEdge;
import org.eclipse.elk.alg.layered.graph.LGraph;
import org.eclipse.elk.alg.layered.graph.LNode;
import org.eclipse.elk.alg.layered.graph.LNode.NodeType;
import org.eclipse.elk.alg.layered.graph.LPort;
import org.eclipse.elk.alg.layered.graph.Layer;
import org.eclipse.elk.alg.layered.options.CuttingStrategy;
import org.eclipse.elk.alg.layered.options.LayerConstraint;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.layered.options.ValidifyStrategy;
import org.eclipse.elk.alg.layered.options.WrappingStrategy;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.util.BasicProgressMonitor;
import org.eclipse.elk.graph.ElkEdge;
import org.eclipse.elk.graph.ElkEdgeSection;
import org.eclipse.elk.graph.ElkLabel;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

import com.google.common.collect.Lists;

/**
 * Tests which cut indices {@link GraphStats} allows, with and without
 * {@link LayeredOptions#WRAPPING_VALIDIFY_FORBIDDEN_INDICES}, and that a wrapped layout keeps the cuts that are not
 * forbidden.
 */
public class GraphStatsTest {

    private static final double TOLERANCE = 1e-9;

    @BeforeClass
    public static void init() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    /** A path {@code n0 -> n1 -> n2 -> n3 -> n4} with one node per layer: every cut but the first is allowed. */
    private static LGraph pathGraph() {
        LGraph graph = new LGraph();
        LNode previous = node(graph, layer(graph));
        for (int i = 1; i < 5; i++) {
            LNode next = node(graph, layer(graph));
            edge(previous, next);
            previous = next;
        }
        return graph;
    }

    /**
     * {@code a -> b, a -> c, b -> d, c -> d, d -> e, e -> f} in the layers {@code [a] [b, c] [d] [e] [f]}: the edges
     * into layers 1 and 2 have different sources or targets, so only cuts before layers 3 and 4 are allowed.
     */
    private static LGraph diamondGraph() {
        LGraph graph = new LGraph();
        LNode a = node(graph, layer(graph));
        Layer layer1 = layer(graph);
        LNode b = node(graph, layer1);
        LNode c = node(graph, layer1);
        LNode d = node(graph, layer(graph));
        LNode e = node(graph, layer(graph));
        LNode f = node(graph, layer(graph));
        edge(a, b);
        edge(a, c);
        edge(b, d);
        edge(c, d);
        edge(d, e);
        edge(e, f);
        return graph;
    }

    /** A sized graph with branches at cut indexes 1, 2, and 3. */
    private static LGraph sizedBranchingGraph(final WrappingStrategy strategy) {
        LGraph graph = new LGraph();
        LNode a = node(graph, layer(graph));
        Layer layer1 = layer(graph);
        LNode b = node(graph, layer1);
        LNode c = node(graph, layer1);
        LNode d = node(graph, layer(graph));
        Layer layer3 = layer(graph);
        LNode e = node(graph, layer3);
        LNode f = node(graph, layer3);
        LNode g = node(graph, layer(graph));
        edge(a, b);
        edge(a, c);
        edge(b, d);
        edge(c, d);
        edge(d, e);
        edge(d, f);
        edge(e, g);
        edge(f, g);

        graph.setProperty(LayeredOptions.WRAPPING_STRATEGY, strategy);
        graph.setProperty(LayeredOptions.ASPECT_RATIO, 1.0);
        for (int i = 0; i < graph.getLayers().size(); i++) {
            for (LNode node : graph.getLayers().get(i).getNodes()) {
                node.getSize().x = i < 2 || i == 4 ? 10 : 30;
                node.getSize().y = 10;
            }
        }
        return graph;
    }

    /**
     * Lays out a path of six nodes with {@code SINGLE_EDGE} wrapping and a manual cut before the fourth node, with the
     * given forbidden indices if they are not {@code null}.
     */
    private static ElkNode layoutWrappedPath(final List<Integer> forbiddenIndices) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        graph.setProperty(LayeredOptions.WRAPPING_STRATEGY, WrappingStrategy.SINGLE_EDGE);
        graph.setProperty(LayeredOptions.WRAPPING_CUTTING_STRATEGY, CuttingStrategy.MANUAL);
        graph.setProperty(LayeredOptions.WRAPPING_CUTTING_CUTS, Lists.newArrayList(3));
        if (forbiddenIndices != null) {
            graph.setProperty(LayeredOptions.WRAPPING_VALIDIFY_FORBIDDEN_INDICES, forbiddenIndices);
        }

        ElkNode previous = null;
        for (int i = 0; i < 6; i++) {
            ElkNode node = ElkGraphUtil.createNode(graph);
            node.setDimensions(30, 30);
            if (previous != null) {
                ElkGraphUtil.createSimpleEdge(previous, node);
            }
            previous = node;
        }

        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());
        return graph;
    }

    /** Lays out a path with a real edge label and wrapping cut validation disabled. */
    private static ElkNode layoutLabeledPath(final WrappingStrategy wrappingStrategy,
            final CuttingStrategy cuttingStrategy, final boolean improveCuts) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        graph.setProperty(LayeredOptions.WRAPPING_STRATEGY, wrappingStrategy);
        graph.setProperty(LayeredOptions.WRAPPING_CUTTING_STRATEGY, cuttingStrategy);
        graph.setProperty(LayeredOptions.WRAPPING_VALIDIFY_STRATEGY, ValidifyStrategy.NO);
        graph.setProperty(LayeredOptions.WRAPPING_MULTI_EDGE_IMPROVE_CUTS, improveCuts);
        graph.setProperty(LayeredOptions.WRAPPING_CUTTING_CUTS, Lists.newArrayList(3, 5));

        ElkNode previous = null;
        for (int i = 0; i < 8; i++) {
            ElkNode node = ElkGraphUtil.createNode(graph);
            node.setDimensions(30, 30);
            if (previous != null) {
                ElkEdge edge = ElkGraphUtil.createSimpleEdge(previous, node);
                if (i == 3) {
                    ElkLabel label = ElkGraphUtil.createLabel(edge);
                    label.setText("edge label");
                    label.setDimensions(24, 12);
                }
            }
            previous = node;
        }

        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());
        return graph;
    }

    /** Whether the fourth node of a path laid out by {@link #layoutWrappedPath(List)} starts a new chunk. */
    private static boolean isWrappedBeforeFourthNode(final ElkNode graph) {
        ElkNode third = graph.getChildren().get(2);
        ElkNode fourth = graph.getChildren().get(3);
        return fourth.getX() < third.getX() && fourth.getY() > third.getY();
    }

    private static Layer layer(final LGraph graph) {
        Layer layer = new Layer(graph);
        graph.getLayers().add(layer);
        return layer;
    }

    private static LNode node(final LGraph graph, final Layer layer) {
        LNode node = new LNode(graph);
        node.setLayer(layer);
        return node;
    }

    private static void edge(final LNode source, final LNode target) {
        LPort sourcePort = new LPort();
        sourcePort.setNode(source);
        LPort targetPort = new LPort();
        targetPort.setNode(target);
        LEdge edge = new LEdge();
        edge.setSource(sourcePort);
        edge.setTarget(targetPort);
    }

    @Test
    public void testCutsAllowedWithoutForbiddenIndices() {
        assertArrayEquals(new boolean[] { false, true, true, true, true },
                new GraphStats(pathGraph()).getCutsAllowed());
        assertArrayEquals(new boolean[] { false, false, false, true, true },
                new GraphStats(diamondGraph()).getCutsAllowed());
    }

    @Test
    public void testForbiddenIndicesForbidOnlyTheListedCuts() {
        LGraph graph = pathGraph();
        graph.setProperty(LayeredOptions.WRAPPING_VALIDIFY_FORBIDDEN_INDICES, Lists.newArrayList(2, 4));
        assertArrayEquals(new boolean[] { false, true, false, true, false }, new GraphStats(graph).getCutsAllowed());
    }

    @Test
    public void testForbiddenIndicesKeepCutsForbiddenByTheGraph() {
        LGraph graph = diamondGraph();
        graph.setProperty(LayeredOptions.WRAPPING_VALIDIFY_FORBIDDEN_INDICES, Lists.newArrayList(3));
        assertArrayEquals(new boolean[] { false, false, false, false, true }, new GraphStats(graph).getCutsAllowed());
    }

    @Test
    public void testForbiddenIndicesOutsideTheLayeringAreIgnored() {
        LGraph graph = pathGraph();
        graph.setProperty(LayeredOptions.WRAPPING_VALIDIFY_FORBIDDEN_INDICES, Lists.newArrayList(-1, 0, 5));
        assertArrayEquals(new boolean[] { false, true, true, true, true }, new GraphStats(graph).getCutsAllowed());
    }

    @Test
    public void testMultiEdgeCutsAvoidLabelDummyLayers() {
        LGraph graph = pathGraph();
        LNode labelDummy = node(graph, graph.getLayers().get(2));
        labelDummy.setType(NodeType.LABEL);
        GraphStats stats = new GraphStats(graph);

        assertTrue(stats.isCutAllowedForMultiEdge(1));
        assertFalse(stats.isCutAllowedForMultiEdge(2));
        assertFalse(stats.isCutAllowedForMultiEdge(3));
        assertTrue(stats.isCutAllowedForMultiEdge(4));
    }

    /** A cut at the start of, inside, or at the end of a long edge would leave a dummy that cannot be joined. */
    @Test
    public void testSingleEdgeCutsAvoidLongEdgeDummies() {
        LGraph graph = pathGraph();
        graph.getLayers().get(2).getNodes().get(0).setType(NodeType.LONG_EDGE);
        graph.getLayers().get(3).getNodes().get(0).setType(NodeType.LONG_EDGE);
        GraphStats stats = new GraphStats(graph);

        assertArrayEquals(new boolean[] { false, true, false, false, false }, stats.getCutsAllowed());
        assertTrue("multi-edge wrapping splits long edges itself", stats.isCutAllowedForMultiEdge(3));
    }

    /**
     * The long edge {@code n2 -> x} is the only edge into the last layer, as {@code x} is alone in there.
     *
     * <pre>
     * elk.layered.wrapping.strategy: SINGLE_EDGE
     * node n2
     * node n3
     * node n4 { layout [ size: 53, 25 ] }
     * node n5
     * node n6
     * node x { elk.layered.layering.layerConstraint: LAST_SEPARATE }
     * edge n2 -> x
     * edge n3 -> n2
     * edge n3 -> n6
     * edge n5 -> n4
     * edge n6 -> n5
     * </pre>
     */
    @Test
    public void testLongEdgeIntoLastSeparateNode() {
        ElkNode graph = singleEdgeGraph();
        ElkNode n2 = ElkGraphUtil.createNode(graph);
        ElkNode n3 = ElkGraphUtil.createNode(graph);
        ElkNode n4 = ElkGraphUtil.createNode(graph);
        n4.setDimensions(53, 25);
        ElkNode n5 = ElkGraphUtil.createNode(graph);
        ElkNode n6 = ElkGraphUtil.createNode(graph);
        ElkNode x = ElkGraphUtil.createNode(graph);
        x.setProperty(LayeredOptions.LAYERING_LAYER_CONSTRAINT, LayerConstraint.LAST_SEPARATE);
        ElkEdge longEdge = ElkGraphUtil.createSimpleEdge(n2, x);
        ElkGraphUtil.createSimpleEdge(n3, n2);
        ElkGraphUtil.createSimpleEdge(n3, n6);
        ElkGraphUtil.createSimpleEdge(n5, n4);
        ElkGraphUtil.createSimpleEdge(n6, n5);

        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());

        assertTrue("x is in the last layer", x.getX() > n4.getX() + n4.getWidth());
        assertConnects(longEdge, n2, x);
    }

    /** The graph of https://github.com/eclipse-elk/elk/issues/874. */
    @Test
    public void testCycleBeforeLastSeparateNode() {
        ElkNode graph = singleEdgeGraph();
        graph.setProperty(LayeredOptions.WRAPPING_CORRECTION_FACTOR, 0.0001);
        ElkNode[] n = new ElkNode[5];
        for (int i = 0; i < n.length; i++) {
            n[i] = ElkGraphUtil.createNode(graph);
        }
        n[4].setProperty(LayeredOptions.LAYERING_LAYER_CONSTRAINT, LayerConstraint.LAST_SEPARATE);
        ElkGraphUtil.createSimpleEdge(n[0], n[1]);
        ElkGraphUtil.createSimpleEdge(n[1], n[2]);
        ElkGraphUtil.createSimpleEdge(n[2], n[3]);
        ElkGraphUtil.createSimpleEdge(n[3], n[1]);
        ElkEdge longEdge = ElkGraphUtil.createSimpleEdge(n[2], n[4]);

        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());

        assertTrue("the last node is in the last layer", n[4].getX() > n[3].getX());
        assertConnects(longEdge, n[2], n[4]);
    }

    /**
     * The partitions put {@code b} into the layer between {@code a} and {@code c}, which the edge {@code a -> c}
     * crosses. The cut before {@code b} lies at the start of that long edge. {@code b} has no edge, so the long edge
     * is the only one at the cut. Cutting there lost the edge without an exception.
     */
    @Test
    public void testCutAtStartOfLongEdge() {
        ElkNode graph = singleEdgeGraph();
        graph.setProperty(CoreOptions.SEPARATE_CONNECTED_COMPONENTS, false);
        graph.setProperty(LayeredOptions.PARTITIONING_ACTIVATE, true);
        graph.setProperty(LayeredOptions.WRAPPING_CUTTING_STRATEGY, CuttingStrategy.MANUAL);
        graph.setProperty(LayeredOptions.WRAPPING_CUTTING_CUTS, Lists.newArrayList(1));
        ElkNode[] n = new ElkNode[3];
        for (int i = 0; i < n.length; i++) {
            n[i] = ElkGraphUtil.createNode(graph);
            n[i].setDimensions(30, 30);
            n[i].setProperty(LayeredOptions.PARTITIONING_PARTITION, i);
        }
        ElkEdge longEdge = ElkGraphUtil.createSimpleEdge(n[0], n[2]);

        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());

        assertConnects(longEdge, n[0], n[2]);
    }

    private static ElkNode singleEdgeGraph() {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        graph.setProperty(LayeredOptions.WRAPPING_STRATEGY, WrappingStrategy.SINGLE_EDGE);
        return graph;
    }

    /** Asserts that the edge runs from the right side of the source to the left side of the target. */
    private static void assertConnects(final ElkEdge edge, final ElkNode source, final ElkNode target) {
        assertEquals("number of edge sections", 1, edge.getSections().size());
        ElkEdgeSection section = edge.getSections().get(0);
        assertEquals("start x", source.getX() + source.getWidth(), section.getStartX(), TOLERANCE);
        assertEquals("start y", source.getY() + source.getHeight() / 2, section.getStartY(), source.getHeight() / 2);
        assertEquals("end x", target.getX(), section.getEndX(), TOLERANCE);
        assertEquals("end y", target.getY() + target.getHeight() / 2, section.getEndY(), target.getHeight() / 2);
    }

    @Test
    public void testArdAllowsBranchedCutOnlyForMultiEdgeWrapping() {
        assertBranchedCutByStrategy(new ARDCutIndexHeuristic());
    }

    @Test
    public void testMsdAllowsBranchedCutOnlyForMultiEdgeWrapping() {
        assertBranchedCutByStrategy(new MSDCutIndexHeuristic());
    }

    private static void assertBranchedCutByStrategy(final ICutIndexCalculator heuristic) {
        LGraph multiEdgeGraph = sizedBranchingGraph(WrappingStrategy.MULTI_EDGE);
        List<Integer> multiEdgeCuts = heuristic.getCutIndexes(multiEdgeGraph, new GraphStats(multiEdgeGraph));
        assertTrue("The heuristic should retain a valid multi-edge cut after a branch: "
                + multiEdgeCuts,
                multiEdgeCuts.contains(3));

        LGraph singleEdgeGraph = sizedBranchingGraph(WrappingStrategy.SINGLE_EDGE);
        List<Integer> singleEdgeCuts = heuristic.getCutIndexes(singleEdgeGraph, new GraphStats(singleEdgeGraph));
        assertFalse("The heuristic must keep the single-edge topology restriction", singleEdgeCuts.contains(2));
        assertFalse("The heuristic must keep the single-edge topology restriction", singleEdgeCuts.contains(3));
    }

    @Test
    public void testSingleEdgeWrappingWithActualEdgeLabelAndValidationDisabled() {
        layoutLabeledPath(WrappingStrategy.SINGLE_EDGE, CuttingStrategy.ARD, false);
    }

    @Test
    public void testMultiEdgeWrappingWithActualEdgeLabelAndCutImprovement() {
        layoutLabeledPath(WrappingStrategy.MULTI_EDGE, CuttingStrategy.MANUAL, true);
    }

    @Test
    public void testManualCutWithoutForbiddenIndices() {
        assertTrue(isWrappedBeforeFourthNode(layoutWrappedPath(null)));
    }

    @Test
    public void testManualCutAllowedNextToForbiddenIndex() {
        assertTrue(isWrappedBeforeFourthNode(layoutWrappedPath(Lists.newArrayList(1))));
    }

    @Test
    public void testManualCutAtForbiddenIndexIsMoved() {
        // The greedy validify strategy moves the cut to the next allowed index
        ElkNode graph = layoutWrappedPath(Lists.newArrayList(3));
        assertFalse(isWrappedBeforeFourthNode(graph));
        ElkNode fourth = graph.getChildren().get(3);
        ElkNode fifth = graph.getChildren().get(4);
        assertTrue(fifth.getX() < fourth.getX() && fifth.getY() > fourth.getY());
    }
}
