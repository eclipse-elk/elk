/*******************************************************************************
 * Copyright (c) 2015, 2020 Kiel University and others.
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
package org.eclipse.elk.alg.layered.compaction;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.util.EnumSet;
import java.util.List;
import java.util.Set;

import org.eclipse.elk.alg.layered.compaction.oned.CGraph;
import org.eclipse.elk.alg.layered.compaction.oned.CGroup;
import org.eclipse.elk.alg.layered.compaction.oned.CNode;
import org.eclipse.elk.alg.layered.compaction.oned.OneDimensionalCompactor;
import org.eclipse.elk.alg.layered.compaction.oned.algs.LongestPathCompaction.CyclicConstraintsException;
import org.eclipse.elk.core.math.ElkRectangle;
import org.eclipse.elk.core.options.Direction;
import org.junit.Test;

public class CompactionTest {

    public static final double EPSILON = 0.0001d;
    
    public static final double SPACING = 5;
    
    @Test
    public void testLeftCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode left = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(left);
        CTestNode right = new CTestNode(new ElkRectangle(30, 0, 20, 20));
        graph.cNodes.add(right);
        
        compacter(graph)
                 .changeDirection(Direction.LEFT)
                 .compact()
                 .finish();
        
        assertEquals(0, left.hitbox.x, EPSILON);
        assertEquals(25, right.hitbox.x, EPSILON);
    }
    
    @Test 
    public void testLeftCompactionEqualCoordinate() {
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode top = new CTestNodeSpacing(new ElkRectangle(0, 0, 20, 20), 0d, 0d);
        graph.cNodes.add(top);
        CTestNode bot = new CTestNodeSpacing(new ElkRectangle(30, 20, 20, 20), 0d, 0d);
        graph.cNodes.add(bot);
        
        compacter(graph)
                .setConstraintAlgorithm(OneDimensionalCompactor.SCANLINE_CONSTRAINTS)
                 .changeDirection(Direction.LEFT)
                 .compact()
                 .finish();
        
        assertEquals(0, top.hitbox.x, EPSILON);
        assertEquals(0, bot.hitbox.x, EPSILON);
    }
    
    @Test
    public void testLeftCompactionSpacingAware() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode left = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(left);
        CTestNode right = new CTestNode(new ElkRectangle(30, 20 + SPACING - 1, 20, 20));
        graph.cNodes.add(right);
        
        compacter(graph)
                 .changeDirection(Direction.LEFT)
                 .compact()
                 .finish();
        
        assertEquals(0, left.hitbox.x, EPSILON);
        assertEquals(25, right.hitbox.x, EPSILON);
    }
    
    @Test
    public void testRightCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode left = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(left);
        CTestNode right = new CTestNode(new ElkRectangle(30, 0, 20, 20));
        graph.cNodes.add(right);
        
        compacter(graph)
                 .changeDirection(Direction.RIGHT)
                 .compact()
                 .finish();
        
        assertEquals(5, left.hitbox.x, EPSILON);
        assertEquals(30, right.hitbox.x, EPSILON);
    }
    
    @Test
    public void testUpCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode upper = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(upper);
        CTestNode lower = new CTestNode(new ElkRectangle(0, 30, 20, 20));
        graph.cNodes.add(lower);
        
        compacter(graph)
                 .changeDirection(Direction.UP)
                 .compact()
                 .finish();
        
        assertEquals(0, upper.hitbox.y, EPSILON);
        assertEquals(25, lower.hitbox.y, EPSILON);
    }
    
    @Test
    public void testDownCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode upper = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(upper);
        CTestNode lower = new CTestNode(new ElkRectangle(0, 30, 20, 20));
        graph.cNodes.add(lower);
        
        compacter(graph)
                 .changeDirection(Direction.DOWN)
                 .compact()
                 .finish();
        
        assertEquals(5, upper.hitbox.y, EPSILON);
        assertEquals(30, lower.hitbox.y, EPSILON);
    }
    
    /**
     * The connection indicates a grouping, not an edge.
     * 
     *   +--+         
     *   |  |     +--+
     *   +--+     |  |
     *            +--+
     *             |  
     *          +--+  
     *          |  |  
     *          +--+ 
     */
    @Test 
    public void testLeftGroupCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode left = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(left);
        CTestNode upperRight = new CTestNode(new ElkRectangle(40, 5, 20, 20));
        graph.cNodes.add(upperRight);
        CTestNode lowerRight = new CTestNode(new ElkRectangle(30, 25, 20, 20));
        graph.cNodes.add(lowerRight);
        
        CGroup group = new CGroup(upperRight, lowerRight);
        graph.cGroups.add(group);
        
        compacter(graph)
                .changeDirection(Direction.LEFT)
                .compact()
                .finish();
        
        assertEquals(0, left.hitbox.x, EPSILON);
        assertEquals(25, upperRight.hitbox.x, EPSILON);
        assertEquals(15, lowerRight.hitbox.x, EPSILON);
    }
    
    /**
     * The connection indicates a grouping, not an edge.
     * 
     *   +--+         
     *   |  |     +--+
     *   +--+     |  |
     *     |      +--+
     *     |          
     *     +--+  
     *     |  |  
     *     +--+ 
     */
    @Test 
    public void testRightGroupCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode left = new CTestNode(new ElkRectangle(0, 5, 20, 20));
        graph.cNodes.add(left);
        CTestNode upperRight = new CTestNode(new ElkRectangle(40, 0, 20, 20));
        graph.cNodes.add(upperRight);
        CTestNode lowerRight = new CTestNode(new ElkRectangle(10, 25, 20, 20));
        graph.cNodes.add(lowerRight);
        
        CGroup group = new CGroup(left, lowerRight);
        graph.cGroups.add(group);
        
        compacter(graph)
                .changeDirection(Direction.RIGHT)
                .compact()
                .finish();
        
        assertEquals(15, left.hitbox.x, EPSILON);
        assertEquals(40, upperRight.hitbox.x, EPSILON);
        assertEquals(25, lowerRight.hitbox.x, EPSILON);
    }
    
    /**
     * The connection indicates a grouping, not an edge.
     * 
     *   +--+         
     *   |  |     
     *   +--+     +--+
     *            |  |
     *     +--+---+--+ 
     *     |  |  
     *     +--+ 
     */
    @Test 
    public void testUpGroupCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode upperLeft = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(upperLeft);
        CTestNode lowerLeft = new CTestNode(new ElkRectangle(5, 40, 20, 20));
        graph.cNodes.add(lowerLeft);
        CTestNode right = new CTestNode(new ElkRectangle(25, 30, 20, 20));
        graph.cNodes.add(right);
        
        CGroup group = new CGroup(lowerLeft, right);
        graph.cGroups.add(group);
        
        compacter(graph)
                .changeDirection(Direction.UP)
                .compact()
                .finish();
        
        assertEquals(0, upperLeft.hitbox.y, EPSILON);
        assertEquals(25, lowerLeft.hitbox.y, EPSILON);
        assertEquals(15, right.hitbox.y, EPSILON);
    }
    
    /**
     * The connection indicates a grouping, not an edge.
     * 
     *   +--+         
     *   |  |     
     *   +--+-----+--+
     *            |  |
     *     +--+   +--+ 
     *     |  |  
     *     +--+ 
     */
    @Test 
    public void testDownGroupCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode upperLeft = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(upperLeft);
        CTestNode lowerLeft = new CTestNode(new ElkRectangle(5, 40, 10, 20));
        graph.cNodes.add(lowerLeft);
        CTestNode right = new CTestNode(new ElkRectangle(25, 10, 20, 20));
        graph.cNodes.add(right);
        
        CGroup group = new CGroup(upperLeft, right);
        graph.cGroups.add(group);
        
        compacter(graph)
                .changeDirection(Direction.DOWN)
                .compact()
                .finish();
        
        assertEquals(15, upperLeft.hitbox.y, EPSILON);
        assertEquals(40, lowerLeft.hitbox.y, EPSILON);
        assertEquals(25, right.hitbox.y, EPSILON);
    }
    
    /**
     * Two separate groups, three nodes each.
     * 
     * Care has to be taken when calculating the initial position of a {@link CGroup} not to include
     * any spacing between the group nodes. (Group nodes are rigidly fixed relative to each other
     * and thus no other spacing should be applied in between them). This test asserts that the
     * initial position of the groups is as expected.
     */
    @Test
    public void testNoSpacingAppliedWithinGroups() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode one = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(one);
        CTestNode two = new CTestNode(new ElkRectangle(20, 10, 20, 20));
        graph.cNodes.add(two);
        CTestNode three = new CTestNode(new ElkRectangle(40, 20, 20, 20));
        graph.cNodes.add(three);
        
        CGroup g1 = new CGroup(one, two, three);
        graph.cGroups.add(g1);
        
        CTestNode four = new CTestNode(new ElkRectangle(22, 80, 20, 20));
        graph.cNodes.add(four);
        CTestNode five = new CTestNode(new ElkRectangle(42, 90, 20, 20));
        graph.cNodes.add(five);
        CTestNode six = new CTestNode(new ElkRectangle(62, 100, 20, 20));
        graph.cNodes.add(six);
        
        CGroup g2 = new CGroup(four, five, six);
        graph.cGroups.add(g2);
        
        compacter(graph)
            .changeDirection(Direction.LEFT)
            .compact()
            .changeDirection(Direction.RIGHT)
            .compact()
            .changeDirection(Direction.UP)
            .compact()
            .changeDirection(Direction.DOWN)
            .compact()
            .finish();

        assertEquals(0, one.hitbox.x, EPSILON);
        assertEquals(20, two.hitbox.x, EPSILON);
        assertEquals(40, three.hitbox.x, EPSILON);
        assertEquals(0, four.hitbox.x, EPSILON);
        assertEquals(20, five.hitbox.x, EPSILON);
        assertEquals(40, six.hitbox.x, EPSILON);
        
        assertEquals(0, one.hitbox.y, EPSILON);
        assertEquals(10, two.hitbox.y, EPSILON);
        assertEquals(20, three.hitbox.y, EPSILON);
        assertEquals(35, four.hitbox.y, EPSILON);
        assertEquals(45, five.hitbox.y, EPSILON);
        assertEquals(55, six.hitbox.y, EPSILON);
    }
    
    /* --------------------------------------------------
     * Testing subsequent calls with different directions
     * -------------------------------------------------- */
    
    @Test 
    public void testSubsequentDirectionsCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNode one = new CTestNode(new ElkRectangle(0, 0, 20, 20));
        graph.cNodes.add(one);
        CTestNode two = new CTestNode(new ElkRectangle(25, 0, 20, 20));
        graph.cNodes.add(two);
        CTestNode three = new CTestNode(new ElkRectangle(0, 25, 20, 20));
        graph.cNodes.add(three);
        CTestNode four = new CTestNode(new ElkRectangle(25, 25, 20, 20));
        graph.cNodes.add(four);
        
        Set<Direction> directions = EnumSet.of(Direction.LEFT, Direction.RIGHT, Direction.UP, Direction.DOWN);
        
        // subsequently apply all combinations of four subsequent compaction steps
        for (Direction d1 : directions) {
            for (Direction d2 : directions) {
                for (Direction d3 : directions) {
                    for (Direction d4 : directions) {
                        
                        compacter(graph)
                            .changeDirection(d1)
                            .compact()
                            .changeDirection(d2)
                            .compact()
                            .changeDirection(d3)
                            .compact()
                            .changeDirection(d4)
                            .compact()
                            .finish();
                
                        // the way we modeled the graph, every node should stay where it is 
                        String currentDirections = d1 + " " + d2 + " " + d3 + " " + d4;
                        assertEquals(currentDirections, 0, one.hitbox.x, EPSILON);
                        assertEquals(currentDirections, 0, one.hitbox.y, EPSILON);
                        
                        assertEquals(currentDirections, 25, two.hitbox.x, EPSILON);
                        assertEquals(currentDirections, 0, two.hitbox.y, EPSILON);
                        
                        assertEquals(currentDirections, 0, three.hitbox.x, EPSILON);
                        assertEquals(currentDirections, 25, three.hitbox.y, EPSILON);
                        
                        assertEquals(currentDirections, 25, four.hitbox.x, EPSILON);
                        assertEquals(currentDirections, 25, four.hitbox.y, EPSILON);
                    }
                }
            }
        }
        
    }
    
    /* --------------------------------------------------
     *        Testing different kinds of spacings.
     * --------------------------------------------------*/
    
    /*
     * We support different spacing values between nodes and edges in vertical and horizontal
     * direction. Thereby "vertical" and "horizontal" depends on the compaction direction.
     * Furthermore, we support individual spacings between any pair of nodes.
     */
    
    /**
     * Horizontal spacing should be preserved when compaction leftwards or rightwards.
     */
    @Test
    public void testHorizontalSpacings() {

        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        // test horizontal direction
        CTestNodeSpacing one = new CTestNodeSpacing(new ElkRectangle(0, 0, 20, 20), 5d, 0d);
        graph.cNodes.add(one);
        CTestNodeSpacing two = new CTestNodeSpacing(new ElkRectangle(50, 0, 20, 20), 7d, 0d);
        graph.cNodes.add(two);
        CTestNodeSpacing three = new CTestNodeSpacing(new ElkRectangle(150, 0, 20, 20), 10d, 0d);
        graph.cNodes.add(three);
        
        compacter(graph)
            .changeDirection(Direction.LEFT)
            .compact()
            .finish();
        
        assertEquals(0, one.hitbox.x, EPSILON);
        assertEquals(27, two.hitbox.x, EPSILON);
        assertEquals(57, three.hitbox.x, EPSILON);
        
        compacter(graph)
            .changeDirection(Direction.RIGHT)
            .compact()
            .finish();
    
        assertEquals(0, one.hitbox.x, EPSILON);
        assertEquals(27, two.hitbox.x, EPSILON);
        assertEquals(57, three.hitbox.x, EPSILON);

        compacter(graph)
            .changeDirection(Direction.LEFT)
            .compact()
            .finish();
    
        assertEquals(0, one.hitbox.x, EPSILON);
        assertEquals(27, two.hitbox.x, EPSILON);
        assertEquals(57, three.hitbox.x, EPSILON);
    }
    
    /**
     * "Two" is "center node". Node "one" is supposed to be blocked by "two", while "three" can move freely.
     */
    @Test
    public void testVerticalSpacingDuringHorizontalCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNodeSpacing one = new CTestNodeSpacing(new ElkRectangle(150, 11, 20, 20), 0d, 10d);
        graph.cNodes.add(one);
        CTestNodeSpacing two = new CTestNodeSpacing(new ElkRectangle(0, 40, 20, 20), 0d, 5d);
        graph.cNodes.add(two);
        CTestNodeSpacing three = new CTestNodeSpacing(new ElkRectangle(150, 76, 20, 20), 0d, 15d);
        graph.cNodes.add(three);
        
        compacter(graph)
            .changeDirection(Direction.LEFT)
            .compact()
            .finish();
        
        assertEquals(20, one.hitbox.x, EPSILON);
        assertEquals(0, two.hitbox.x, EPSILON);
        assertEquals(0, three.hitbox.x, EPSILON);
    }
    
    /**
     * Vertical spacing should be preserved when compaction upwards or downwards.
     */
    @Test
    public void testVeticalSpacings() {

        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        // test horizontal direction
        CTestNodeSpacing one = new CTestNodeSpacing(new ElkRectangle(0, 0, 20, 20), 0d, 5d);
        graph.cNodes.add(one);
        CTestNodeSpacing two = new CTestNodeSpacing(new ElkRectangle(0, 50, 20, 20), 0d, 7d);
        graph.cNodes.add(two);
        CTestNodeSpacing three = new CTestNodeSpacing(new ElkRectangle(0, 150, 20, 20), 0d, 10d);
        graph.cNodes.add(three);
        
        compacter(graph)
            .changeDirection(Direction.UP)
            .compact()
            .finish();
        
        assertEquals(0, one.hitbox.y, EPSILON);
        assertEquals(27, two.hitbox.y, EPSILON);
        assertEquals(57, three.hitbox.y, EPSILON);
        
        compacter(graph)
            .changeDirection(Direction.DOWN)
            .compact()
            .finish();
        
        assertEquals(0, one.hitbox.y, EPSILON);
        assertEquals(27, two.hitbox.y, EPSILON);
        assertEquals(57, three.hitbox.y, EPSILON);
        
        compacter(graph)
            .changeDirection(Direction.UP)
            .compact()
            .finish();
        
        assertEquals(0, one.hitbox.y, EPSILON);
        assertEquals(27, two.hitbox.y, EPSILON);
        assertEquals(57, three.hitbox.y, EPSILON);
    }
    
    /**
     * "Two" is "center node". Node "one" is supposed to be blocked by "two", while "three" can move freely.
     */
    @Test
    public void testHorizontalSpacingDuringVerticalCompaction() {
        
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        
        CTestNodeSpacing one = new CTestNodeSpacing(new ElkRectangle(16, 150, 20, 20), 5d, 0d);
        graph.cNodes.add(one);
        CTestNodeSpacing two = new CTestNodeSpacing(new ElkRectangle(40, 0, 20, 20), 10d, 0d);
        graph.cNodes.add(two);
        CTestNodeSpacing three = new CTestNodeSpacing(new ElkRectangle(76, 150, 20, 20), 15d, 0d);
        graph.cNodes.add(three);
        
        compacter(graph)
            .changeDirection(Direction.UP)
            .compact()
            .finish();
        
        assertEquals(20, one.hitbox.y, EPSILON);
        assertEquals(0, two.hitbox.y, EPSILON);
        assertEquals(0, three.hitbox.y, EPSILON);
    }
    
    /**
     * Both left hitboxes have center x=5. The short hitbox leaves the scanline before the right hitbox enters.
     * The tall hitbox must still be active so the scanline can link it to the right hitbox.
     *
     * <pre>
     * y range    x=0                        x=30
     *  0..5      [tall]
     *  5..10     [tall, short]
     * 10..12     [tall]
     * 12..16     [tall] ------------------> [right]
     * 16..20     [tall]
     * </pre>
     */
    @Test
    public void testEqualCentersKeepBothScanlineIntervals() {
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        CTestNode tall = new CTestNode(new ElkRectangle(0, 0, 10, 20));
        CTestNode shortNode = new CTestNode(new ElkRectangle(0, 5, 10, 5));
        CTestNode right = new CTestNode(new ElkRectangle(30, 12, 10, 4));
        graph.cNodes.addAll(List.of(tall, shortNode, right));

        new OneDimensionalCompactor(graph).changeDirection(Direction.LEFT);

        assertTrue(tall.constraints.contains(right));
    }

    /**
     * The top row places group A to the left of group B. The bottom row constrains the same groups in reverse.
     * A separate group can be processed even though the other two groups form a cycle.
     *
     * <pre>
     * y=0    [A top]    --> [B top]
     * y=50   [B bottom] --> [A bottom]
     * y=80                               [independent]
     * </pre>
     */
    @Test
    public void testCyclicGroupConstraintsLeaveHitboxesUnchanged() {
        CGraph graph = new CGraph(EnumSet.allOf(Direction.class));
        CTestNode aTop = new CTestNode(new ElkRectangle(0, 0, 10, 10));
        CTestNode aBottom = new CTestNode(new ElkRectangle(50, 50, 10, 10));
        CTestNode bTop = new CTestNode(new ElkRectangle(50, 0, 10, 10));
        CTestNode bBottom = new CTestNode(new ElkRectangle(0, 50, 10, 10));
        CTestNode independent = new CTestNode(new ElkRectangle(80, 80, 10, 10));
        graph.cNodes.addAll(List.of(aTop, aBottom, bTop, bBottom, independent));
        graph.cGroups.add(new CGroup(aTop, aBottom));
        graph.cGroups.add(new CGroup(bTop, bBottom));
        OneDimensionalCompactor compactor = new OneDimensionalCompactor(graph).changeDirection(Direction.LEFT);

        assertThrows(CyclicConstraintsException.class, compactor::compact);
        // Reject the whole compaction pass, including movement of the independently processed group.
        assertEquals(List.of(0.0, 50.0, 50.0, 0.0, 80.0),
                graph.cNodes.stream().map(node -> node.hitbox.x).toList());
    }

    ////////////////////////////////// Internal Convenience API //////////////////////////////////
    
    private OneDimensionalCompactor compacter(final CGraph graph) {
        return new OneDimensionalCompactor(graph)
            .setConstraintAlgorithm(OneDimensionalCompactor.QUADRATIC_CONSTRAINTS);
        
        // TODO test the other constraint algorithm as well
    }
    
    public static class CTestNode extends CNode {

        public CTestNode(ElkRectangle rect) {
            this.hitbox = rect;
        }
        
        @Override
        public double getHorizontalSpacing() {
            return SPACING;
        }

        @Override
        public double getVerticalSpacing() {
            return SPACING;
        }

        @Override
        public void applyElementPosition() {
            hitbox.x = hitbox.x;
        }

        @Override
        public double getElementPosition() {
            return hitbox.x;
        }
        
        @Override
        public String toString() {
            return ""; // dont spam the debug output
        }
    }
    
    public static class CTestNodeSpacing extends CTestNode {

        private double hSpacing;
        private double vSpacing;
        
        public CTestNodeSpacing(final ElkRectangle rect, final double hSpacing, final double vSpacing) {
            super(rect);
            this.hSpacing = hSpacing;
            this.vSpacing = vSpacing;
        }
        
        @Override
        public double getHorizontalSpacing() {
            return hSpacing;
        }
        
        @Override
        public double getVerticalSpacing() {
            return vSpacing;
        }
    }
}
