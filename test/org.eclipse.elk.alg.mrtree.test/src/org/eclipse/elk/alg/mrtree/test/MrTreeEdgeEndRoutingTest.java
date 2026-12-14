/*******************************************************************************
 * Copyright (c) 2026 Obeo and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.
 *
 * SPDX-License-Identifier: EPL-2.0
 *******************************************************************************/
package org.eclipse.elk.alg.mrtree.test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.List;

import org.eclipse.elk.alg.mrtree.options.EdgeRoutingMode;
import org.eclipse.elk.alg.mrtree.options.MrTreeMetaDataProvider;
import org.eclipse.elk.alg.mrtree.options.MrTreeOptions;
import org.eclipse.elk.alg.mrtree.options.OrderWeighting;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.data.LayoutMetaDataService;
import org.eclipse.elk.core.math.ElkMath;
import org.eclipse.elk.core.math.ElkRectangle;
import org.eclipse.elk.core.math.KVector;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.Direction;
import org.eclipse.elk.core.util.BasicProgressMonitor;
import org.eclipse.elk.graph.ElkBendPoint;
import org.eclipse.elk.graph.ElkConnectableShape;
import org.eclipse.elk.graph.ElkEdge;
import org.eclipse.elk.graph.ElkEdgeSection;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/** Tests edge approaches independently of node placement in all four layout directions. */
@RunWith(Parameterized.class)
public class MrTreeEdgeEndRoutingTest {
    private static final double EPSILON = 0.0001d;
    private final Direction direction;
    private final double flowX;
    private final double flowY;

    @Parameters(name = "{0}")
    public static Collection<Object[]> directions() {
        return Arrays.asList(new Object[][] {
            {Direction.DOWN, 0d, 1d}, {Direction.UP, 0d, -1d},
            {Direction.RIGHT, 1d, 0d}, {Direction.LEFT, -1d, 0d}
        });
    }

    public MrTreeEdgeEndRoutingTest(final Direction direction, final double flowX, final double flowY) {
        this.direction = direction;
        this.flowX = flowX;
        this.flowY = flowY;
    }

    @BeforeClass
    public static void initializeLayout() {
        LayoutMetaDataService.getInstance().registerLayoutMetaDataProviders(
                new CoreOptions(), new MrTreeMetaDataProvider());
    }

    @Test
    public void edgeEndsFollowLayoutDirection() {
        ElkNode graph = createTree(60, 20, EdgeRoutingMode.AVOID_OVERLAP, true);
        layout(graph);
        List<ElkEdge> edges = graph.getContainedEdges();
        for (ElkEdge edge : edges) {
            List<KVector> route = points(edge);
            assertSegment(route.get(0), route.get(1), 20);
            assertSegment(route.get(route.size() - 2), route.get(route.size() - 1), 20);
        }
    }

    @Test
    public void approachDoesNotChangePlacementOrAnchors() {
        ElkNode control = createTree(60, 0, EdgeRoutingMode.AVOID_OVERLAP, true);
        ElkNode graph = createTree(60, 20, EdgeRoutingMode.AVOID_OVERLAP, true);
        layout(control);
        layout(graph);
        assertPlacementEquals(control, graph);
        List<ElkEdge> controlEdges = control.getContainedEdges();
        List<ElkEdge> edges = graph.getContainedEdges();
        for (int i = 0; i < edges.size(); i++) {
            List<KVector> before = points(controlEdges.get(i));
            List<KVector> after = points(edges.get(i));
            assertPointEquals(before.get(0), after.get(0));
            assertPointEquals(before.get(before.size() - 1), after.get(after.size() - 1));
        }
    }

    @Test
    public void approachIsShortenedWhenSpaceIsInsufficient() {
        ElkNode graph = createTree(30, 20, EdgeRoutingMode.AVOID_OVERLAP, false);
        ElkNode control = createTree(30, 0, EdgeRoutingMode.AVOID_OVERLAP, false);
        layout(graph);
        layout(control);
        assertPlacementEquals(control, graph);
        List<ElkEdge> edges = graph.getContainedEdges();
        for (ElkEdge edge : edges) {
            List<KVector> route = points(edge);
            assertSegment(route.get(0), route.get(1), 20);
            assertSegment(route.get(route.size() - 2), route.get(route.size() - 1), 10);
        }
    }

    @Test
    public void repeatedLayoutsKeepPlacementAndRoutes() {
        ElkNode graph = createTree(60, 20, EdgeRoutingMode.AVOID_OVERLAP, true);
        ElkNode reference = createTree(60, 20, EdgeRoutingMode.AVOID_OVERLAP, true);
        layout(reference);
        for (int iteration = 0; iteration < 5; iteration++) {
            layout(graph);
            assertPlacementEquals(reference, graph);
            assertRoutesEqual(reference, graph);
        }
    }

    @Test
    public void middleToMiddleIgnoresApproachLength() {
        ElkNode control = createTree(60, 0, EdgeRoutingMode.MIDDLE_TO_MIDDLE, true);
        ElkNode graph = createTree(60, 20, EdgeRoutingMode.MIDDLE_TO_MIDDLE, true);
        layout(control);
        layout(graph);
        assertPlacementEquals(control, graph);
        assertRoutesEqual(control, graph);
    }

    @Test
    public void approachPreservesTargetLevelClearance() {
        ElkNode graph = createTargetLevelClearanceTree(20);
        ElkNode control = createTargetLevelClearanceTree(0);
        layout(graph);
        layout(control);
        assertPlacementEquals(control, graph);
        List<ElkEdge> edges = graph.getContainedEdges();
        List<KVector> route = points(edges.get(0));
        assertSegment(route.get(route.size() - 2), route.get(route.size() - 1), 20);
        List<ElkNode> nodes = graph.getChildren();
        // Node 1 is inset from the front of its level; the diagonal must clear node 2.
        assertRouteAvoidsNode(route, nodes.get(2));
    }

    @Test
    public void adjacentBranchesRemainSeparated() {
        for (double endLength : new double[] {20, 10}) {
            for (double startLength : new double[] {20, 10}) {
                assertClearanceTreeRouting(startLength, endLength);
            }
        }
    }

    @Test
    public void clearanceDetourDoesNotReverseLayoutDirection() {
        ElkNode graph = createTargetLevelClearanceTree(20);
        graph.setProperty(CoreOptions.SPACING_NODE_NODE, 30d);
        layout(graph);
        List<ElkEdge> edges = graph.getContainedEdges();
        for (ElkEdge edge : edges) {
            List<KVector> route = points(edge);
            for (int i = 1; i < route.size(); i++) {
                KVector start = route.get(i - 1);
                KVector end = route.get(i);
                double distance = (end.x - start.x) * flowX + (end.y - start.y) * flowY;
                assertTrue("Clearance detour reverses the layout direction", distance >= -EPSILON);
            }
        }
        assertEdgesAvoidUnrelatedNodes(graph);
    }

    private void assertClearanceTreeRouting(final double startLength, final double endLength) {
        ElkNode graph = createTargetLevelClearanceTree(endLength);
        ElkNode control = createTargetLevelClearanceTree(0);
        graph.setProperty(CoreOptions.SPACING_EDGE_NODE, startLength);
        control.setProperty(CoreOptions.SPACING_EDGE_NODE, startLength);
        layout(graph);
        layout(control);
        assertPlacementEquals(control, graph);
        List<ElkEdge> edges = graph.getContainedEdges();
        List<ElkEdge> controlEdges = control.getContainedEdges();
        for (int i = 0; i < edges.size(); i++) {
            List<KVector> route = points(edges.get(i));
            List<KVector> before = points(controlEdges.get(i));
            assertPointEquals(before.get(0), route.get(0));
            assertPointEquals(before.get(before.size() - 1), route.get(route.size() - 1));
            assertSegment(route.get(route.size() - 2), route.get(route.size() - 1), endLength);
        }
        List<ElkNode> nodes = graph.getChildren();
        List<ElkEdge> branches = nodes.get(0).getOutgoingEdges();
        for (int i = 0; i < branches.size(); i++) {
            List<KVector> route = points(branches.get(i));
            assertSegment(route.get(0), route.get(1), startLength);
            for (int j = i + 1; j < branches.size(); j++) {
                assertRoutesDoNotCross(route, points(branches.get(j)));
            }
        }
        assertEdgesAvoidUnrelatedNodes(graph);
    }

    private static void assertRoutesDoNotCross(final List<KVector> route, final List<KVector> other) {
        for (int i = 1; i < route.size(); i++) {
            for (int j = 1; j < other.size(); j++) {
                assertFalse("Sibling branches cross", ElkMath.intersects(route.get(i - 1), route.get(i),
                        other.get(j - 1), other.get(j)));
            }
        }
    }

    private static void assertEdgesAvoidUnrelatedNodes(final ElkNode graph) {
        List<ElkNode> nodes = graph.getChildren();
        List<ElkEdge> edges = graph.getContainedEdges();
        for (ElkEdge edge : edges) {
            List<ElkConnectableShape> sources = edge.getSources();
            List<ElkConnectableShape> targets = edge.getTargets();
            List<KVector> route = points(edge);
            for (ElkNode node : nodes) {
                if (!sources.contains(node) && !targets.contains(node)) {
                    assertRouteAvoidsNode(route, node);
                }
            }
        }
    }

    private ElkNode createTargetLevelClearanceTree(final double endLength) {
        int[][] sizes = {
            {196, 76}, {78, 41}, {177, 164}, {81, 198}, {32, 91}, {154, 73},
            {111, 148}, {88, 17}, {46, 128}, {47, 51}, {44, 94}, {83, 153}
        };
        int[] parents = {-1, 0, 0, 2, 3, 0, 3, 4, 7, 5, 6, 0};
        ElkNode graph = createGraph(41, endLength, EdgeRoutingMode.AVOID_OVERLAP);
        List<ElkNode> nodes = new ArrayList<>();
        for (int[] size : sizes) {
            ElkNode node = ElkGraphUtil.createNode(graph);
            // Transpose sizes so the horizontal cases exercise the same geometry.
            node.setDimensions(direction.isHorizontal() ? size[1] : size[0],
                    direction.isHorizontal() ? size[0] : size[1]);
            nodes.add(node);
        }
        for (int i = 1; i < parents.length; i++) {
            ElkGraphUtil.createSimpleEdge(nodes.get(parents[i]), nodes.get(i));
        }
        return graph;
    }

    private static void assertRouteAvoidsNode(final List<KVector> route, final ElkNode node) {
        ElkRectangle interior = new ElkRectangle(node.getX() + EPSILON, node.getY() + EPSILON,
                node.getWidth() - 2 * EPSILON, node.getHeight() - 2 * EPSILON);
        for (int i = 1; i < route.size(); i++) {
            KVector start = route.get(i - 1);
            KVector end = route.get(i);
            assertFalse("Edge segment " + start + " -> " + end + " crosses an unrelated node",
                    ElkMath.intersects(interior, start, end) || ElkMath.contains(interior, start, end));
        }
    }

    private ElkNode createTree(final double nodeGap, final double endLength,
            final EdgeRoutingMode mode, final boolean mixedSizes) {
        ElkNode graph = createGraph(nodeGap, endLength, mode);
        ElkNode root = ElkGraphUtil.createNode(graph);
        root.setDimensions(150, 70);
        for (int index = 0; index < 4; index++) {
            ElkNode child = ElkGraphUtil.createNode(graph);
            child.setDimensions(mixedSizes && index == 0 ? 37 : 150, mixedSizes && index == 0 ? 57 : 70);
            ElkGraphUtil.createSimpleEdge(root, child);
        }
        return graph;
    }

    private ElkNode createGraph(final double nodeGap, final double endLength, final EdgeRoutingMode mode) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, MrTreeOptions.ALGORITHM_ID);
        graph.setProperty(CoreOptions.DIRECTION, direction);
        graph.setProperty(CoreOptions.SPACING_NODE_NODE, nodeGap);
        graph.setProperty(CoreOptions.SPACING_EDGE_NODE, 20d);
        graph.setProperty(MrTreeOptions.EDGE_END_TEXTURE_LENGTH, endLength);
        graph.setProperty(MrTreeOptions.EDGE_ROUTING_MODE, mode);
        graph.setProperty(MrTreeOptions.WEIGHTING, OrderWeighting.MODEL_ORDER);
        return graph;
    }

    private static void layout(final ElkNode graph) {
        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());
    }

    private void assertSegment(final KVector start, final KVector end, final double length) {
        assertEquals("Segment X", flowX * length, end.x - start.x, EPSILON);
        assertEquals("Segment Y", flowY * length, end.y - start.y, EPSILON);
    }

    private static void assertPlacementEquals(final ElkNode expected, final ElkNode actual) {
        assertEquals(expected.getWidth(), actual.getWidth(), EPSILON);
        assertEquals(expected.getHeight(), actual.getHeight(), EPSILON);
        List<ElkNode> expectedChildren = expected.getChildren();
        List<ElkNode> actualChildren = actual.getChildren();
        assertEquals(expectedChildren.size(), actualChildren.size());
        for (int i = 0; i < expectedChildren.size(); i++) {
            ElkNode before = expectedChildren.get(i);
            ElkNode after = actualChildren.get(i);
            assertEquals(before.getX(), after.getX(), EPSILON);
            assertEquals(before.getY(), after.getY(), EPSILON);
            assertEquals(before.getWidth(), after.getWidth(), EPSILON);
            assertEquals(before.getHeight(), after.getHeight(), EPSILON);
        }
    }

    private static void assertRoutesEqual(final ElkNode expected, final ElkNode actual) {
        List<ElkEdge> expectedEdges = expected.getContainedEdges();
        List<ElkEdge> actualEdges = actual.getContainedEdges();
        assertEquals(expectedEdges.size(), actualEdges.size());
        for (int i = 0; i < expectedEdges.size(); i++) {
            List<KVector> before = points(expectedEdges.get(i));
            List<KVector> after = points(actualEdges.get(i));
            assertEquals(before.size(), after.size());
            for (int j = 0; j < before.size(); j++) {
                assertPointEquals(before.get(j), after.get(j));
            }
        }
    }

    private static void assertPointEquals(final KVector expected, final KVector actual) {
        assertEquals(expected.x, actual.x, EPSILON);
        assertEquals(expected.y, actual.y, EPSILON);
    }

    private static List<KVector> points(final ElkEdge edge) {
        List<ElkEdgeSection> sections = edge.getSections();
        ElkEdgeSection section = sections.get(0);
        List<KVector> result = new ArrayList<>();
        result.add(new KVector(section.getStartX(), section.getStartY()));
        List<ElkBendPoint> bends = section.getBendPoints();
        for (ElkBendPoint bend : bends) {
            result.add(new KVector(bend.getX(), bend.getY()));
        }
        result.add(new KVector(section.getEndX(), section.getEndY()));
        return result;
    }
}
